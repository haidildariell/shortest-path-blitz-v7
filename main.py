"""Shortest Path Blitz solver v7 (evolution of v5; v6 benchmarked slower).

Reads one case from /input/<id>.in, writes answers to /output/<id>.out.
One Dijkstra run per distinct query source, stopping as soon as every
target of that source is settled. Standard library only, exact integer
arithmetic throughout (answers can pass 2**53; no floats anywhere).

Kept from v5 (the winning structure): packed-int edges and heap keys
(distance in the high bits, node in the low bits), Dial's 3 circular
buckets for weights 0..2, Dial over absolute distances for max_w <= 64,
bidirectional Dijkstra per pair when distinct pairs are few (<= 100),
s == t answered 0 while grouping, no-edge fast path.

Micro-patches over v5 (named weak points, each measured locally):
- Integer parsing through the stdlib C JSON scanner (_json) on a
  whitespace-to-comma translation of the input: ~35-40% faster than
  map(int, data.split()) on large cases, with that map as the fallback
  for anything the scanner rejects (leading zeros, doubled spaces).
  Importing the full json package is avoided; _json alone is cheap.
- Edge/query fields are taken as stride slices of the parsed int list
  (C loops) and max_w is a C max() over the weight slice, instead of
  consuming a token iterator three/two items at a time in Python.
- Heap Dijkstra uses a fresh [INF] * n distance list when sources are
  few (one C list build, no token-stamp check per edge) and keeps the
  token-stamp array when sources are many (fresh lists would dominate).
- Target flags are a bytearray instead of a list of ints.
- Search direction: when distinct targets are less than half the
  distinct sources, the graph is reversed once and searches run per
  target instead of per source.
- The packed node field width adapts to n instead of assuming 15 bits.
- Monotone graphs (every edge lower-to-higher or the reverse, checked
  with a C map over the endpoint slices) use a single relaxation pass
  in node order instead of a heap; many-source tiny-reach cases use a
  budgeted label-correcting stack search with heap fallback.
"""

import heapq
import os

try:
    import _json
except ImportError:  # pragma: no cover - _json ships with CPython
    _json = None

INF = 1 << 62
_WS_TO_COMMA = bytes.maketrans(b" \n\r\t", b",,,,")


class _ScanCtx:
    object_hook = None
    object_pairs_hook = None
    parse_float = float
    parse_int = int
    parse_constant = int
    strict = True
    memo = {}


def _parse_ints(data):
    if _json is not None and len(data) > 20000:
        try:
            scan = _json.make_scanner(_ScanCtx())
            text = "[" + data.translate(_WS_TO_COMMA).strip(b",").decode() + "]"
            return scan(text, 0)[0]
        except Exception:
            pass
    return list(map(int, data.split()))


def _run_bi(s, t, adj, radj, dist_f, tok_f, sf, dist_b, tok_b, sb, shift, mask):
    # Bidirectional Dijkstra for one (s, t) pair. Exact for non-negative
    # weights, including 0. mu tracks the best s-t path seen across any
    # edge joining the forward-visited and backward-visited sets; the
    # search stops once the two heap tops sum to at least mu.
    heappush = heapq.heappush
    heappop = heapq.heappop
    inf = INF
    mu = inf
    dist_f[s] = 0
    tok_f[s] = sf
    dist_b[t] = 0
    tok_b[t] = sb
    hf = [s]
    hb = [t]
    while hf and hb:
        if hf[0] <= hb[0]:
            key = heappop(hf)
            d = key >> shift
            u = key & mask
            if tok_f[u] != sf or d != dist_f[u]:
                continue
            if tok_b[u] == sb:
                nd = d + dist_b[u]
                if nd < mu:
                    mu = nd
            if d + (hb[0] >> shift) >= mu:
                break
            for e in adj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if tok_f[v] != sf:
                    tok_f[v] = sf
                    dist_f[v] = nd
                    heappush(hf, (nd << shift) | v)
                    if tok_b[v] == sb:
                        x = nd + dist_b[v]
                        if x < mu:
                            mu = x
                elif nd < dist_f[v]:
                    dist_f[v] = nd
                    heappush(hf, (nd << shift) | v)
                    if tok_b[v] == sb:
                        x = nd + dist_b[v]
                        if x < mu:
                            mu = x
        else:
            key = heappop(hb)
            d = key >> shift
            u = key & mask
            if tok_b[u] != sb or d != dist_b[u]:
                continue
            if tok_f[u] == sf:
                nd = d + dist_f[u]
                if nd < mu:
                    mu = nd
            if d + (hf[0] >> shift) >= mu:
                break
            for e in radj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if tok_b[v] != sb:
                    tok_b[v] = sb
                    dist_b[v] = nd
                    heappush(hb, (nd << shift) | v)
                    if tok_f[v] == sf:
                        x = nd + dist_f[v]
                        if x < mu:
                            mu = x
                elif nd < dist_b[v]:
                    dist_b[v] = nd
                    heappush(hb, (nd << shift) | v)
                    if tok_f[v] == sf:
                        x = nd + dist_f[v]
                        if x < mu:
                            mu = x
    return -1 if mu == inf else mu


def _heap_fresh_all(by_src, adj, n, ans, shift, mask):
    # Few sources: a fresh distance list per source costs one C build
    # and removes the token check from every edge relaxation.
    heappush = heapq.heappush
    heappop = heapq.heappop
    inf = INF
    flag = bytearray(n)
    for s, tgt in by_src.items():
        for t in tgt:
            flag[t] = 1
        dist = [inf] * n
        dist[s] = 0
        heap = [s]
        remaining = len(tgt)
        while heap:
            key = heappop(heap)
            d = key >> shift
            u = key & mask
            if d != dist[u]:
                continue
            if flag[u]:
                flag[u] = 0
                for qi in tgt[u]:
                    ans[qi] = d
                remaining -= 1
                if remaining == 0:
                    break
            for e in adj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if nd < dist[v]:
                    dist[v] = nd
                    heappush(heap, (nd << shift) | v)
        for t in tgt:
            flag[t] = 0


def _heap_stamp_all(by_src, adj, n, ans, shift, mask):
    # Many sources: token stamps avoid rebuilding the distance list.
    heappush = heapq.heappush
    heappop = heapq.heappop
    dist = [0] * n
    tok = [0] * n
    flag = bytearray(n)
    stamp = 0
    for s, tgt in by_src.items():
        stamp += 1
        for t in tgt:
            flag[t] = 1
        dist[s] = 0
        tok[s] = stamp
        heap = [s]
        remaining = len(tgt)
        while heap:
            key = heappop(heap)
            d = key >> shift
            u = key & mask
            if tok[u] != stamp or d != dist[u]:
                continue
            if flag[u]:
                flag[u] = 0
                for qi in tgt[u]:
                    ans[qi] = d
                remaining -= 1
                if remaining == 0:
                    break
            for e in adj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if tok[v] != stamp or nd < dist[v]:
                    tok[v] = stamp
                    dist[v] = nd
                    heappush(heap, (nd << shift) | v)
        for t in tgt:
            flag[t] = 0


def _ddial_all(by_src, adj, n, ans, shift, mask):
    # Dial over absolute distances: buckets map a distance to the nodes
    # queued at it, and a small heap holds the distances that own a
    # non-empty bucket. One heap step serves a whole bucket, which wins
    # when the weight range is small and many nodes share a distance.
    heappush = heapq.heappush
    heappop = heapq.heappop
    dist = [0] * n
    tok = [0] * n
    flag = bytearray(n)
    stamp = 0
    for s, tgt in by_src.items():
        stamp += 1
        for t in tgt:
            flag[t] = 1
        dist[s] = 0
        tok[s] = stamp
        buckets = {0: [s]}
        active = [0]
        remaining = len(tgt)
        while active:
            d = heappop(active)
            bk = buckets.get(d)
            if not bk:
                continue
            del buckets[d]
            while bk:
                u = bk.pop()
                if tok[u] != stamp or dist[u] != d:
                    continue
                if flag[u]:
                    flag[u] = 0
                    for qi in tgt[u]:
                        ans[qi] = d
                    remaining -= 1
                    if remaining == 0:
                        break
                for e in adj[u]:
                    v = e & mask
                    nd = d + (e >> shift)
                    if tok[v] != stamp or nd < dist[v]:
                        tok[v] = stamp
                        dist[v] = nd
                        b = buckets.get(nd)
                        if b is None:
                            buckets[nd] = [v]
                            heappush(active, nd)
                        else:
                            b.append(v)
            if remaining == 0:
                break
        for t in tgt:
            flag[t] = 0


def _dial3_all(by_src, adj, n, ans, shift, mask):
    # Weights are only 0, 1, 2: three circular buckets hold every queued
    # node, because a relaxed distance is at most cur + 2. Buckets are
    # plain stacks; nodes in one bucket share one distance.
    nxt = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
    dist = [0] * n
    tok = [0] * n
    flag = bytearray(n)
    stamp = 0
    for s, tgt in by_src.items():
        stamp += 1
        for t in tgt:
            flag[t] = 1
        b0 = [s]
        b1 = []
        b2 = []
        buckets = (b0, b1, b2)
        dist[s] = 0
        tok[s] = stamp
        cur = 0
        bi = 0
        queued = 1
        remaining = len(tgt)
        while queued:
            bk = buckets[bi]
            if not bk:
                cur += 1
                bi += 1
                if bi == 3:
                    bi = 0
                continue
            u = bk.pop()
            queued -= 1
            if tok[u] != stamp or dist[u] != cur:
                continue
            if flag[u]:
                flag[u] = 0
                for qi in tgt[u]:
                    ans[qi] = cur
                remaining -= 1
                if remaining == 0:
                    break
            row = nxt[bi]
            for e in adj[u]:
                v = e & mask
                w = e >> shift
                nd = cur + w
                if tok[v] != stamp or nd < dist[v]:
                    tok[v] = stamp
                    dist[v] = nd
                    buckets[row[w]].append(v)
                    queued += 1
        for t in tgt:
            flag[t] = 0


def _dag_all(by_src, adj, n, ans, shift, mask, forward):
    # Every edge goes from a lower to a higher node (or the reverse):
    # one relaxation pass in node order is exact, no heap at all.
    inf = INF
    for s, tgt in by_src.items():
        dist = [inf] * n
        dist[s] = 0
        if forward:
            stop = max(tgt)
            for u in range(s, stop + 1):
                d = dist[u]
                if d == inf:
                    continue
                for e in adj[u]:
                    v = e & mask
                    nd = d + (e >> shift)
                    if nd < dist[v]:
                        dist[v] = nd
        else:
            stop = min(tgt)
            for u in range(s, stop - 1, -1):
                d = dist[u]
                if d == inf:
                    continue
                for e in adj[u]:
                    v = e & mask
                    nd = d + (e >> shift)
                    if nd < dist[v]:
                        dist[v] = nd
        for t, lst in tgt.items():
            dv = dist[t]
            if dv != inf:
                for qi in lst:
                    ans[qi] = dv


def _spfa_stamp_all(by_src, adj, n, ans, shift, mask, budget):
    # Label-correcting stack search for many sources with tiny reach:
    # no heap operations, each improvement re-queues its node once.
    # Returns False if the pop budget is blown (shape was not tiny
    # after all); the caller then redoes the work with the heap engine.
    dist = [0] * n
    tok = [0] * n
    inq = bytearray(n)
    stamp = 0
    pops = 0
    for s, tgt in by_src.items():
        stamp += 1
        dist[s] = 0
        tok[s] = stamp
        stack = [s]
        inq[s] = 1
        while stack:
            u = stack.pop()
            inq[u] = 0
            pops += 1
            if pops > budget:
                return False
            d = dist[u]
            for e in adj[u]:
                v = e & mask
                nd = d + (e >> shift)
                if tok[v] != stamp or nd < dist[v]:
                    tok[v] = stamp
                    dist[v] = nd
                    if not inq[v]:
                        inq[v] = 1
                        stack.append(v)
        for t, lst in tgt.items():
            if tok[t] == stamp:
                dv = dist[t]
                for qi in lst:
                    ans[qi] = dv
    return True


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or os.environ.get("SP_IN") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or os.environ.get("SP_OUT") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    ints = _parse_ints(data)
    n = ints[0]
    m = ints[1]
    q = ints[2]
    e_end = 3 + 3 * m
    us = ints[3:e_end:3]
    vs = ints[4:e_end:3]
    ws = ints[5:e_end:3]
    ss = ints[e_end::2]
    ts = ints[e_end + 1::2]
    shift = n.bit_length()
    if shift < 15:
        shift = 15
    mask = (1 << shift) - 1
    ans = [-1] * q
    if not m:
        for qi, (s, t) in enumerate(zip(ss, ts)):
            if s == t:
                ans[qi] = 0
        by_src = {}
    else:
        # Group queries by source; within a source, by target. s == t
        # is answered 0 here and never enters a search.
        by_src = {}
        for qi, (s, t) in enumerate(zip(ss, ts)):
            if s == t:
                ans[qi] = 0
                continue
            d = by_src.get(s)
            if d is None:
                by_src[s] = {t: [qi]}
            else:
                lst = d.get(t)
                if lst is None:
                    d[t] = [qi]
                else:
                    lst.append(qi)
    if m and by_src:
        adj = [[] for _ in range(n)]
        for u, v, w in zip(us, vs, ws):
            adj[u].append(v | (w << shift))
        max_w = max(ws)
        pairs_total = sum(len(d) for d in by_src.values())
        if pairs_total <= 100:
            # Few distinct pairs on a large graph: one bidirectional
            # search per pair explores far less than a full search
            # per source.
            radj = [[] for _ in range(n)]
            for u, v, w in zip(us, vs, ws):
                radj[v].append(u | (w << shift))
            dist_f = [0] * n
            tok_f = [0] * n
            dist_b = [0] * n
            tok_b = [0] * n
            sf = 0
            sb = 0
            for s, tgt in by_src.items():
                for t, qis in tgt.items():
                    sf += 1
                    sb += 1
                    d = _run_bi(s, t, adj, radj, dist_f, tok_f, sf,
                                dist_b, tok_b, sb, shift, mask)
                    for qi in qis:
                        ans[qi] = d
        else:
            reversed_graph = False
            if len(by_src) > 20:
                # Fewer distinct targets than sources: reverse the
                # graph once and search per target instead.
                targets = set()
                for d in by_src.values():
                    targets.update(d)
                if len(targets) * 2 < len(by_src):
                    radj = [[] for _ in range(n)]
                    for u, v, w in zip(us, vs, ws):
                        radj[v].append(u | (w << shift))
                    adj = radj
                    reversed_graph = True
                    by_tgt = {}
                    for qi, (s, t) in enumerate(zip(ss, ts)):
                        if s == t:
                            continue
                        d = by_tgt.get(t)
                        if d is None:
                            by_tgt[t] = {s: [qi]}
                        else:
                            lst = d.get(s)
                            if lst is None:
                                d[s] = [qi]
                            else:
                                lst.append(qi)
                    by_src = by_tgt
            if len(by_src) * n <= 3000000 and all(map(int.__lt__, us, vs)):
                _dag_all(by_src, adj, n, ans, shift, mask, not reversed_graph)
            elif len(by_src) * n <= 3000000 and all(map(int.__gt__, us, vs)):
                _dag_all(by_src, adj, n, ans, shift, mask, reversed_graph)
            elif max_w <= 2:
                _dial3_all(by_src, adj, n, ans, shift, mask)
            elif max_w <= 64:
                _ddial_all(by_src, adj, n, ans, shift, mask)
            elif len(by_src) * n <= 3000000:
                _heap_fresh_all(by_src, adj, n, ans, shift, mask)
            elif len(by_src) > 1000 and m <= 4 * n:
                budget = 3 * m + 5 * len(by_src) + 100000
                if not _spfa_stamp_all(by_src, adj, n, ans, shift, mask, budget):
                    _heap_stamp_all(by_src, adj, n, ans, shift, mask)
            else:
                _heap_stamp_all(by_src, adj, n, ans, shift, mask)
    out = "\n".join(map(str, ans))
    if q:
        out += "\n"
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write(out)


main()
