#!/usr/bin/env python3
"""Single-file deterministic solver for the CLIPP street-cleaning problem.

    python clipp_solver.py INSTANCE.txt OUTPUT.txt [--quiet]

Everything (parsing, shortest paths, construction, improvement, validation,
output) lives in this file and uses only the Python standard library.

Determinism: no random numbers of any kind (no pseudo-random generator), no
time limits and no clock-dependent decisions. Every step is a fixed rule with
fixed tie-breaking, so the same instance always gives exactly the same output.

Pipeline
  1. Exact integer objective. With q_v the capacity of the cleaning vehicle,
     score = (1-a) + sum_j delta(j, q_v), additive over cleaned streets;
     scores are computed with integers and fractions (no rounding).
  2. Exact upper bound (fractional knapsack over service time): a solution
     that reaches it is proven optimal.
  3. Tiny instances (few useful streets): exact Held-Karp + fleet partition DP.
  4. Construction, exact shortest paths (Dijkstra) and exact Split DP:
     a. mixed fleet: every capacity class serves exactly the streets whose
        requirement equals its capacity (zero water waste): one nearest-
        neighbour tour per class, cut optimally into that class's vehicles;
     b. nearest-neighbour giant tours for the whole fleet, cut by the Split DP
        (optional streets may be skipped between routes) for several fleet
        orders; the best construction is kept.
     Streets left over are inserted at their cheapest feasible position.
  5. Deterministic local search: orientation flips and or-opt moves inside
     each route, accepted only when they shorten it.
  6. Post-processing on the materialised walks: every useful street that a
     vehicle traverses is cleaned by the best vehicle traversing it (optimal
     for fixed walks), services made redundant by such free cleaning are
     dropped, and the freed time is filled with optional streets.
  7. Internal validation with the official rules before writing.
"""

import sys
from array import array
from fractions import Fraction
from heapq import heappop, heappush

INF = 1 << 60
CAPACITY = {"S": 10, "M": 20, "L": 30}


# ---------------------------------------------------------------- instance --
class Instance:
    def __init__(self, text: str):
        tokens = text.split()
        if len(tokens) < 6:
            raise ValueError("invalid header")
        self.n = int(tokens[0])
        self.m = int(tokens[1])
        self.T = int(tokens[2])
        self.C = int(tokens[3])
        self.depot = int(tokens[4])
        self.alpha_text = tokens[5]
        self.alpha = Fraction(tokens[5])
        pos = 6
        m = self.m
        self.a = [0] * m
        self.b = [0] * m
        self.dir = [0] * m
        self.t = [0] * m
        self.L = [0] * m
        self.cat = [""] * m
        self.R = [0] * m
        for j in range(m):
            a, b, d, t, length, cat, req = tokens[pos:pos + 7]
            pos += 7
            self.a[j], self.b[j], self.dir[j] = int(a), int(b), int(d)
            self.t[j], self.L[j], self.cat[j], self.R[j] = int(t), int(length), cat, int(req)
        self.fleet = tokens[pos:pos + self.C]
        if len(self.fleet) != self.C:
            raise ValueError("vehicle line does not match C")
        self.q = [CAPACITY[x] for x in self.fleet]
        # adjacency: out[u] = [(v, time, street)], inn[v] = [(u, time, street)]
        self.out = [[] for _ in range(self.n)]
        self.inn = [[] for _ in range(self.n)]
        for j in range(m):
            a, b, t = self.a[j], self.b[j], self.t[j]
            self.out[a].append((b, t, j))
            self.inn[b].append((a, t, j))
            if self.dir[j] == 2:
                self.out[b].append((a, t, j))
                self.inn[a].append((b, t, j))


class Objective:
    """Score in exact integer units: score = (base + sum gains) / scale."""

    def __init__(self, ins: Instance):
        al = ins.alpha
        if not 0 <= al <= 1:
            raise ValueError("alpha outside [0, 1]")
        elig = [j for j in range(ins.m) if ins.cat[j] in ("M", "O")]
        lmax = sum(ins.L[j] for j in elig)
        wmax = sum((30 - ins.R[j]) * ins.L[j] for j in elig)
        lf = lmax if lmax > 0 else 1
        wf = wmax if wmax > 0 else 1
        num, den = al.numerator, al.denominator
        self.scale = den * lf * wf
        self.base = (den - num) * lf * wf
        cov = num * wf if lmax > 0 else 0
        pen = (den - num) * lf if wmax > 0 else 0
        self.gain = {}
        for qq in (10, 20, 30):
            row = [None] * ins.m
            for j in elig:
                if qq >= ins.R[j]:
                    row[j] = ins.L[j] * (cov - pen * (qq - ins.R[j]))
            self.gain[qq] = row
        self.lmax, self.wmax = lmax, wmax

    def score(self, value: int) -> float:
        return (self.base + value) / self.scale


# ---------------------------------------------------------- shortest paths --
def dijkstra_all(adj, n, src):
    dist = [INF] * n
    dist[src] = 0
    heap = [(0, src)]
    while heap:
        d, u = heappop(heap)
        if d != dist[u]:
            continue
        for v, t, _ in adj[u]:
            nd = d + t
            if nd < dist[v]:
                dist[v] = nd
                heappush(heap, (nd, v))
    return dist


class Distances:
    """Point-to-point shortest paths with cut-off bounds and a cache."""

    def __init__(self, ins: Instance, fd, td):
        self.ins = ins
        self.out = ins.out
        self.n = ins.n
        self.fd, self.td = fd, td
        self.depot = ins.depot
        self.cache = {}
        self.queries = 0
        self.expanded = 0

    def d(self, u: int, v: int, bound: int = INF) -> int:
        """Exact d(u, v) if it is <= bound, otherwise INF."""
        if u == v:
            return 0
        if u == self.depot:
            x = self.fd[v]
            return x if x <= bound else INF
        if v == self.depot:
            x = self.td[u]
            return x if x <= bound else INF
        key = u * self.n + v
        c = self.cache.get(key)
        if c is not None:
            if c >= 0:
                return c if c <= bound else INF
            if bound <= -c - 1:
                return INF
        self.queries += 1
        # A path through the depot gives a valid upper bound.
        dist = {u: 0}
        heap = [(0, u)]
        out = self.out
        exp = 0
        while heap:
            du, x = heappop(heap)
            if du > bound:
                break
            if du != dist[x]:
                continue
            if x == v:
                self.cache[key] = du
                self.expanded += exp
                return du
            exp += 1
            for y, t, _ in out[x]:
                nd = du + t
                if nd <= bound and nd < dist.get(y, INF):
                    dist[y] = nd
                    heappush(heap, (nd, y))
        self.expanded += exp
        if bound >= INF:
            self.cache[key] = INF
            return INF
        self.cache[key] = -(bound + 1)
        return INF

    def path(self, u: int, v: int):
        """Shortest path u -> v as (nodes, streets)."""
        if u == v:
            return [u], []
        dist = {u: 0}
        prev = {}
        heap = [(0, u)]
        out = self.out
        while heap:
            du, x = heappop(heap)
            if du != dist[x]:
                continue
            if x == v:
                break
            for y, t, j in out[x]:
                nd = du + t
                if nd < dist.get(y, INF):
                    dist[y] = nd
                    prev[y] = (x, j)
                    heappush(heap, (nd, y))
        if v not in dist:
            raise ValueError(f"no path {u}->{v}")
        nodes, streets = [v], []
        x = v
        while x != u:
            x, j = prev[x]
            nodes.append(x)
            streets.append(j)
        nodes.reverse()
        streets.reverse()
        return nodes, streets


# ------------------------------------------------------------------ helpers --
class Problem:
    """Useful streets as tasks; oriented task o = 2*k (a->b) or 2*k+1 (b->a)."""

    def __init__(self, ins: Instance, obj: Objective, log):
        self.ins, self.obj, self.log = ins, obj, log
        self.fd = dijkstra_all(ins.out, ins.n, ins.depot)
        self.td = dijkstra_all(ins.inn, ins.n, ins.depot)
        self.dist = Distances(ins, self.fd, self.td)
        caps = sorted(set(ins.q))
        self.caps = caps
        T, fd, td = ins.T, self.fd, self.td
        streets, impossible = [], []
        for j in range(ins.m):
            c = ins.cat[j]
            if c not in ("M", "O"):
                continue
            best = None
            for qq in caps:
                g = obj.gain[qq][j]
                if g is not None and (best is None or g > best):
                    best = g
            if best is None:
                if c == "M":
                    impossible.append(j)
                continue
            if c == "O" and best <= 0:
                continue
            a, b, t = ins.a[j], ins.b[j], ins.t[j]
            ok = fd[a] + t + td[b] <= T or (ins.dir[j] == 2 and fd[b] + t + td[a] <= T)
            if not ok:
                if c == "M":
                    impossible.append(j)
                continue
            streets.append(j)
        self.impossible = impossible
        self.street = streets                      # task k -> street id
        self.k = len(streets)
        self.task_of = {j: k for k, j in enumerate(streets)}
        K = self.k
        self.mand = [ins.cat[j] == "M" for j in streets]
        self.time = [ins.t[j] for j in streets]
        self.st = [0] * (2 * K)
        self.en = [0] * (2 * K)
        self.has = [False] * (2 * K)
        for k, j in enumerate(streets):
            a, b, t = ins.a[j], ins.b[j], ins.t[j]
            self.st[2 * k], self.en[2 * k] = a, b
            self.has[2 * k] = fd[a] + t + td[b] <= T
            if ins.dir[j] == 2:
                self.st[2 * k + 1], self.en[2 * k + 1] = b, a
                self.has[2 * k + 1] = fd[b] + t + td[a] <= T
        # gain per capacity (None = cannot clean; optional negative -> None)
        self.g = {}
        for qq in caps:
            row = []
            for k, j in enumerate(streets):
                x = obj.gain[qq][j]
                if x is not None and not self.mand[k] and x <= 0:
                    x = None
                row.append(x)
            self.g[qq] = row
        self.best_gain = [max((self.g[qq][k] for qq in caps if self.g[qq][k] is not None),
                              default=0) for k in range(K)]

    def oris(self, k):
        r = []
        if self.has[2 * k]:
            r.append(2 * k)
        if self.has[2 * k + 1]:
            r.append(2 * k + 1)
        return r


# ------------------------------------------------------------- upper bound --
def upper_bound(P: Problem) -> int:
    """Fractional knapsack over service time (deadheading relaxed)."""
    ins = P.ins
    cap = ins.C * ins.T
    value = 0
    items = []
    for k in range(P.k):
        g = P.best_gain[k]
        if P.mand[k]:
            value += g
            cap -= P.time[k]
        elif g > 0:
            items.append((Fraction(g, max(1, P.time[k])), g, P.time[k]))
    items.sort(key=lambda x: x[0], reverse=True)
    cap = max(0, cap)
    for _, g, t in items:
        if t <= cap:
            value += g
            cap -= t
        else:
            value += g * cap // t
            break
    return value


# ------------------------------------------------------------ construction --
def nn_tour(P: Problem, tasks, start_node=None):
    """Nearest-neighbour giant tour over `tasks` (oriented choice on the fly)."""
    ins = P.ins
    out = ins.out
    by_start = {}
    for k in tasks:
        for o in P.oris(k):
            by_start.setdefault(P.st[o], []).append(o)
    for lst in by_start.values():
        lst.sort()
    left = set(tasks)
    cur = ins.depot if start_node is None else start_node
    tour = []
    n = ins.n
    while left:
        # multi-target Dijkstra from cur until a node starting a free task settles
        dist = {cur: 0}
        heap = [(0, cur)]
        found = None
        while heap:
            du, x = heappop(heap)
            if du != dist[x]:
                continue
            lst = by_start.get(x)
            if lst:
                cand = None
                for o in lst:
                    if (o >> 1) in left:
                        cand = o
                        break
                # lazily drop served entries
                if cand is None:
                    del by_start[x]
                else:
                    found = cand
                    break
            for y, t, _ in out[x]:
                nd = du + t
                if nd < dist.get(y, INF):
                    dist[y] = nd
                    heappush(heap, (nd, y))
        if found is None:
            break  # remaining tasks unreachable from cur (cannot happen if strongly ok)
        tour.append(found)
        left.discard(found >> 1)
        cur = P.en[found]
    return tour


def split(P: Problem, tour, order, record=True):
    """Exact Split of a giant tour for vehicles in `order`.

    Segments are served consecutively by one vehicle each; optional tasks may
    be skipped between segments. Returns (value, routes by vehicle) or None.
    """
    ins = P.ins
    T, fd, td = ins.T, P.fd, P.td
    n = len(tour)
    if n == 0:
        return 0, {}
    D = P.dist
    st, en, tm = P.st, P.en, P.time
    A = [0] * (n + 1)          # A[i] = sum_{k<i} (t_k + link_k)
    for i in range(n):
        o = tour[i]
        A[i + 1] = A[i] + tm[o >> 1]
        if i + 1 < n:
            A[i + 1] += D.d(en[o], st[tour[i + 1]])
    head = [fd[st[tour[i]]] - A[i] for i in range(n)]      # nonincreasing in i
    tail = [A[i + 1] + td[en[tour[i]]] for i in range(n)]   # time(s,e) = head[s] + tail[e]
    mand = [P.mand[o >> 1] for o in tour]
    NEG = -INF
    prev = [NEG] * (n + 1)
    prev[0] = 0
    # prefix skip: F[i] with no vehicles requires tasks < i all optional
    for i in range(n):
        prev[i + 1] = prev[i] if (prev[i] > NEG and not mand[i]) else NEG
    choices = []
    gcache = {}
    for v in order:
        qq = ins.q[v]
        if qq not in gcache:
            G = [0] * (n + 1)
            bad = [-1] * n     # last index <= i whose task blocks this capacity
            last = -1
            row = P.g[qq]
            for i in range(n):
                x = row[tour[i] >> 1]
                if x is None:
                    if mand[i]:
                        last = i
                    x = 0
                G[i + 1] = G[i] + x
                bad[i] = last
            gcache[qq] = (G, bad)
        G, bad = gcache[qq]
        cur = [NEG] * (n + 1)
        ch = array("i", [0]) * (n + 1) if record else None
        cur[0] = prev[0]
        # monotone deque over s of prev[s] - G[s]
        dq = []
        dh = 0
        lo = 0
        nxt = 0     # next s to push
        for e in range(n):
            # push s <= e
            while nxt <= e:
                val = prev[nxt]
                if val > NEG:
                    key = val - G[nxt]
                    while len(dq) > dh and dq[-1][0] <= key:
                        dq.pop()
                    dq.append((key, nxt))
                nxt += 1
            while lo <= e and head[lo] + tail[e] > T:
                lo += 1
            lb = max(lo, bad[e] + 1)
            while dh < len(dq) and dq[dh][1] < lb:
                dh += 1
            best = prev[e + 1]
            code = -1
            if cur[e] > NEG and not mand[e] and cur[e] > best:
                best = cur[e]
                code = -2
            if dh < len(dq) and lb <= e:
                cand = dq[dh][0] + G[e + 1]
                if cand > best:
                    best = cand
                    code = dq[dh][1]
            cur[e + 1] = best
            if record:
                ch[e + 1] = code
            if len(dq) > 4096 and dh > 2048:
                del dq[:dh]
                dh = 0
        choices.append(ch)
        prev = cur
    if prev[n] <= NEG:
        return None
    if not record:
        return prev[n], None
    routes = {}
    i = n
    for idx in range(len(order) - 1, -1, -1):
        ch = choices[idx]
        while i > 0:
            c = ch[i]
            if c == -1:
                break          # vehicle idx unused at prefix i -> previous vehicle
            if c == -2:
                i -= 1         # skipped optional task
                continue
            routes[order[idx]] = tour[c:i]
            i = c
            break
    # remaining prefix (if any) must be optional skips with no vehicles
    return prev[n], routes


# ------------------------------------------------------------- local search --
def value_weight(P: Problem, factor=None):
    """Seconds of route time that one gain unit is worth.

    The marginal value of fleet time is the gain/time ratio of the break item
    of the fractional knapsack behind the upper bound (service time plus a
    deadhead allowance). Time is then priced at that ratio, so a cheaper detour
    with some water waste can beat a zero-waste vehicle that costs more time.
    If everything fits, time is cheap and value dominates.
    """
    if factor is None:
        factor = 1.0
    ins = P.ins
    tot_t = sum(P.time) or 1
    tot_g = sum(abs(x) for x in P.best_gain) or 1
    loose = 8.0 * tot_t / tot_g
    cap = ins.C * ins.T * 0.85 - sum(P.time[k] for k in range(P.k) if P.mand[k])
    items = sorted(((P.best_gain[k] / max(1, P.time[k]), P.time[k]) for k in range(P.k)
                    if not P.mand[k] and P.best_gain[k] > 0), reverse=True)
    ratio = None
    for r, t in items:
        if t > cap:
            ratio = r
            break
        cap -= t
    if ratio is None or ratio <= 0:
        return factor * loose
    return factor * min(loose, 1.0 / ratio)


class Search:
    """Routes as task sequences joined by shortest paths."""

    def __init__(self, P: Problem, log, kv_factor=None):
        self.P, self.log = P, log
        ins = P.ins
        self.T = ins.T
        self.C = ins.C
        self.D = P.dist
        self.routes = [[] for _ in range(self.C)]
        self.link = [[0] for _ in range(self.C)]   # link[r][h]: travel into gap h
        self.rtime = [0] * self.C
        self.where = [-1] * P.k                    # route of task, -1 = absent
        self.pos = [0] * P.k
        self.ori = [P.oris(k)[0] if P.oris(k) else 0 for k in range(P.k)]
        # value weight: score units -> "seconds", so that an average task is
        # worth RHO times its own traversal time.
        self.kv = value_weight(P, kv_factor)
        self.big = 50.0 * ins.T            # penalty per absent mandatory task
        self.gv = {qq: [x if x is not None else 0 for x in P.g[qq]] for qq in P.caps}
        self.blocked = set()
        self._neighbours()

    # ---- neighbourhood lists (k nearest tasks by travel time) ----
    def _neighbours(self):
        P = self.P
        ins = P.ins
        K = P.k
        KN = 16 if K > 20000 else 24
        limit = 600 if K > 20000 else 2500
        by_start, by_end = {}, {}
        for o in range(2 * K):
            if P.has[o]:
                by_start.setdefault(P.st[o], []).append(o)
                by_end.setdefault(P.en[o], []).append(o)
        out, inn = ins.out, ins.inn
        succ_node, pred_node = {}, {}

        def scan(src, adj, table):
            dist = {src: 0}
            heap = [(0, src)]
            found = []
            seen = set()
            settled = 0
            while heap and len(seen) < KN and settled < limit:
                du, x = heappop(heap)
                if du != dist[x]:
                    continue
                settled += 1
                for o in table.get(x, ()):
                    k = o >> 1
                    found.append((du, o))
                    seen.add(k)
                for y, t, _ in adj[x]:
                    nd = du + t
                    if nd < dist.get(y, INF):
                        dist[y] = nd
                        heappush(heap, (nd, y))
            return found

        ends = sorted(by_end)
        starts = sorted(by_start)
        cache = P.dist.cache
        n = ins.n
        for u in ends:
            f = scan(u, out, by_start)
            succ_node[u] = f
            for du, o in f:
                cache[u * n + P.st[o]] = du
        for w in starts:
            f = scan(w, inn, by_end)
            pred_node[w] = f
            for du, o in f:
                cache[P.en[o] * n + w] = du
        self.succ_node, self.pred_node = succ_node, pred_node
        # adjacency between tasks for the ruin step (nearest first)
        adjt = []
        for k in range(K):
            best = {}
            for o in P.oris(k):
                for du, x in succ_node.get(P.en[o], ()):
                    kk = x >> 1
                    if kk != k and du < best.get(kk, INF):
                        best[kk] = du
                for du, x in pred_node.get(P.st[o], ()):
                    kk = x >> 1
                    if kk != k and du < best.get(kk, INF):
                        best[kk] = du
            adjt.append([kk for _, kk in sorted((d, kk) for kk, d in best.items())][:2 * KN])
        self.adj = adjt

    # ---- basic bookkeeping ----
    def set_routes(self, seqs):
        P = self.P
        for k in range(P.k):
            self.where[k] = -1
        for r in range(self.C):
            seq = list(seqs[r]) if r < len(seqs) else []
            self.routes[r] = seq
            self._rebuild(r)

    def _rebuild(self, r):
        P, D = self.P, self.D
        seq = self.routes[r]
        st, en = P.st, P.en
        dep = P.ins.depot
        link = [0] * (len(seq) + 1)
        prev = dep
        total = 0
        for h, o in enumerate(seq):
            k = o >> 1
            self.where[k] = r
            self.pos[k] = h
            self.ori[k] = o
            x = D.d(prev, st[o])
            link[h] = x
            total += x + P.time[k]
            prev = en[o]
        x = D.d(prev, dep)
        link[len(seq)] = x
        total += x
        self.link[r] = link
        self.rtime[r] = total

    def _reindex(self, r, frm=0):
        seq = self.routes[r]
        where, pos = self.where, self.pos
        for h in range(frm, len(seq)):
            k = seq[h] >> 1
            where[k] = r
            pos[k] = h

    def value_of(self, r=None):
        P = self.P
        tot = 0
        rs = range(self.C) if r is None else (r,)
        for rr in rs:
            row = self.gv[P.ins.q[rr]]
            for o in self.routes[rr]:
                tot += row[o >> 1]
        return tot

    def absent_mand(self):
        P = self.P
        return [k for k in range(P.k) if self.where[k] < 0 and P.mand[k]]

    def key(self):
        """Lexicographic quality: (absent mandatory, -value, total time)."""
        return (len(self.absent_mand()), -self.value_of(), sum(self.rtime))

    # ---- insertion ----
    def best_insertion(self, k, full_scan=False):
        """Best (delta_cost, r, h, o, added) for absent task k, or None.

        Candidate gaps: next to the task's nearest predecessors/successors
        (granular neighbourhood) and the two depot gaps of every route.
        """
        P, D = self.P, self.D
        T = self.T
        st, en = P.st, P.en
        tk = P.time[k]
        dep = P.ins.depot
        kv = self.kv
        q = P.ins.q
        gk = [P.g[q[r]][k] for r in range(self.C)]
        routes, links, rtime = self.routes, self.link, self.rtime
        where, pos = self.where, self.pos
        dd = D.d
        best_cost = None
        best = None
        cands = []
        for o in P.oris(k):
            s, e = st[o], en[o]
            for du, x in self.pred_node.get(s, ()):
                kk = x >> 1
                r = where[kk]
                if r >= 0 and kk != k and gk[r] is not None and routes[r][pos[kk]] == x:
                    cands.append((r, pos[kk] + 1, o, du, -1))
            for du, x in self.succ_node.get(e, ()):
                kk = x >> 1
                r = where[kk]
                if r >= 0 and kk != k and gk[r] is not None and routes[r][pos[kk]] == x:
                    cands.append((r, pos[kk], o, -1, du))
            fs, te = P.fd[s], P.td[e]
            for r in range(self.C):
                if gk[r] is None:
                    continue
                n = len(routes[r])
                if n == 0:
                    cands.append((r, 0, o, fs, te))
                elif full_scan:
                    for h in range(n + 1):
                        cands.append((r, h, o, -1, -1))
                else:
                    lk = links[r]
                    if fs <= lk[0]:
                        cands.append((r, 0, o, fs, -1))
                    if te <= lk[n]:
                        cands.append((r, n, o, -1, te))
        for r, h, o, din, dout in cands:
            lk = links[r]
            lh = lk[h]
            slack = T - rtime[r] + lh - tk
            if slack < 0:
                continue
            seq = routes[r]
            if din < 0:
                u = en[seq[h - 1]] if h > 0 else dep
                din = dd(u, st[o], slack)
                if din >= INF:
                    continue
            if din > slack:
                continue
            if dout < 0:
                w = st[seq[h]] if h < len(seq) else dep
                dout = dd(en[o], w, slack - din)
                if dout >= INF:
                    continue
            elif din + dout > slack:
                continue
            added = din + tk + dout - lh
            cost = added - kv * gk[r]
            if best_cost is None or cost < best_cost:
                best_cost = cost
                best = (cost, r, h, o, added)
        return best

    def insert(self, k, r, h, o, added):
        P = self.P
        seq = self.routes[r]
        dep = P.ins.depot
        D = self.D
        u = P.en[seq[h - 1]] if h > 0 else dep
        w = P.st[seq[h]] if h < len(seq) else dep
        din = D.d(u, P.st[o])
        dout = D.d(P.en[o], w)
        seq.insert(h, o)
        link = self.link[r]
        link[h] = dout
        link.insert(h, din)
        self.rtime[r] += added
        self.ori[k] = o
        self._reindex(r, h)

    def remove_range(self, r, i, j):
        """Remove positions i..j-1 of route r; return removed oriented tasks."""
        P, D = self.P, self.D
        seq = self.routes[r]
        removed = seq[i:j]
        dep = P.ins.depot
        u = P.en[seq[i - 1]] if i > 0 else dep
        w = P.st[seq[j]] if j < len(seq) else dep
        link = self.link[r]
        old = sum(link[i:j + 1]) + sum(P.time[o >> 1] for o in removed)
        new = D.d(u, w)
        del seq[i:j]
        del link[i:j]
        link[i] = new
        self.rtime[r] += new - old
        for o in removed:
            self.where[o >> 1] = -1
        self._reindex(r, i)
        return removed

    # ---- ruin and recreate ----
    def snapshot(self, rs):
        return {r: (list(self.routes[r]), list(self.link[r]), self.rtime[r]) for r in rs}

    def restore(self, snap, touched_tasks):
        for k in touched_tasks:
            self.where[k] = -1
        for r, (seq, link, t) in snap.items():
            self.routes[r] = seq
            self.link[r] = link
            self.rtime[r] = t
            for h, o in enumerate(seq):
                k = o >> 1
                self.where[k] = r
                self.pos[k] = h
                self.ori[k] = o

    def cost(self, nabs, value, ttime):
        return self.big * nabs - self.kv * value + ttime

    def _seq_time(self, seq):
        P, D = self.P, self.D
        dep = P.ins.depot
        prev, tot = dep, 0
        for o in seq:
            tot += D.d(prev, P.st[o]) + P.time[o >> 1]
            prev = P.en[o]
        return tot + D.d(prev, dep)

    def polish_route(self, r, max_len=400):
        """Orientation flips and or-opt (chains of 1-3) inside one route."""
        P, D = self.P, self.D
        seq = self.routes[r]
        if len(seq) < 2 or len(seq) > max_len:
            return False
        dep = P.ins.depot
        st, en = P.st, P.en
        improved_any = False
        for _ in range(6):
            improved = False
            # orientation flips
            for h in range(len(seq)):
                o = seq[h]
                f = o ^ 1
                if not P.has[f]:
                    continue
                u = en[seq[h - 1]] if h > 0 else dep
                w = st[seq[h + 1]] if h + 1 < len(seq) else dep
                old = D.d(u, st[o]) + D.d(en[o], w)
                new = D.d(u, st[f], old)
                if new >= INF:
                    continue
                new2 = D.d(en[f], w, old - new)
                if new2 < INF and new + new2 < old:
                    seq[h] = f
                    improved = True
            # or-opt
            n = len(seq)
            for ln in (1, 2, 3):
                i = 0
                while i + ln <= n:
                    u = en[seq[i - 1]] if i > 0 else dep
                    w = st[seq[i + ln]] if i + ln < n else dep
                    chain = seq[i:i + ln]
                    cs, ce = st[chain[0]], en[chain[-1]]
                    gain = D.d(u, cs) + D.d(ce, w) - D.d(u, w)
                    if gain <= 0:
                        i += 1
                        continue
                    rest = seq[:i] + seq[i + ln:]
                    best = None
                    for h in range(len(rest) + 1):
                        if h == i:
                            continue
                        a = en[rest[h - 1]] if h > 0 else dep
                        b = st[rest[h]] if h < len(rest) else dep
                        base = D.d(a, b)
                        x = D.d(a, cs, gain + base)
                        if x >= INF:
                            continue
                        y = D.d(ce, b, gain + base - x)
                        if y >= INF:
                            continue
                        c = x + y - base
                        if c < gain and (best is None or c < best[0]):
                            best = (c, h)
                    if best is not None:
                        h = best[1]
                        seq[:] = rest[:h] + chain + rest[h:]
                        improved = True
                    i += 1
            if not improved:
                break
            improved_any = True
        if improved_any:
            self._rebuild(r)
        return improved_any

    def polish(self):
        changed = False
        for r in range(self.C):
            if self.polish_route(r):
                changed = True
        return changed

    def fill_mandatory(self):
        P = self.P
        for k in sorted((k for k in range(P.k) if self.where[k] < 0 and P.mand[k]),
                        key=lambda k: (-P.time[k], k)):
            bi = self.best_insertion(k, full_scan=True)
            if bi is not None:
                self.insert(k, *bi[1:])

    def fill(self, full_scan=False):
        """Greedy insertion of absent tasks (mandatory first, then by value/time)."""
        P = self.P
        changed = True
        rounds = 0
        while changed and rounds < 4:
            changed = False
            rounds += 1
            blocked = getattr(self, "blocked", ())
            absent = [k for k in range(P.k) if self.where[k] < 0 and k not in blocked]
            absent.sort(key=lambda k: (0 if P.mand[k] else 1, -P.best_gain[k] / max(1, P.time[k]), k))
            for k in absent:
                bi = self.best_insertion(k, full_scan=full_scan or P.mand[k])
                if bi is not None:
                    self.insert(k, *bi[1:])
                    changed = True


def exact_small(P: Problem, log):
    """Exact optimum for few useful tasks: Held-Karp + fleet partition DP."""
    ins = P.ins
    K = P.k
    if K == 0:
        return [[] for _ in range(ins.C)]
    D = P.dist
    T = ins.T
    st, en = P.st, P.en
    oris = [P.oris(k) for k in range(K)]
    full = 1 << K
    # H[mask] = {o: min time from depot serving mask, ending with oriented o}
    H = [None] * full
    for k in range(K):
        for o in oris[k]:
            t0 = P.fd[st[o]] + P.time[k]
            if t0 + P.td[en[o]] <= T:
                H.__setitem__(1 << k, H[1 << k] or {})
                H[1 << k][o] = (t0, -1)
    for mask in range(1, full):
        row = H[mask]
        if not row:
            continue
        for o, (t, _) in list(row.items()):
            e = en[o]
            rest = (full - 1) ^ mask
            while rest:
                bit = rest & -rest
                rest ^= bit
                k2 = bit.bit_length() - 1
                for o2 in oris[k2]:
                    nt = t + D.d(e, st[o2]) + P.time[k2]
                    if nt + P.td[en[o2]] > T:
                        continue
                    nm = mask | bit
                    if H[nm] is None:
                        H[nm] = {}
                    old = H[nm].get(o2)
                    if old is None or nt < old[0]:
                        H[nm][o2] = (nt, o)
    closed = [INF] * full
    last = [-1] * full
    closed[0] = 0
    for mask in range(1, full):
        if H[mask]:
            for o, (t, _) in H[mask].items():
                tt = t + P.td[en[o]]
                if tt < closed[mask]:
                    closed[mask], last[mask] = tt, o
    req = sum(1 << k for k in range(K) if P.mand[k])
    # vehicles: at most K of each capacity matter
    count = {}
    vehicles = []
    for v in sorted(range(ins.C), key=lambda v: (-ins.q[v], v)):
        if count.get(ins.q[v], 0) < K:
            count[ins.q[v]] = count.get(ins.q[v], 0) + 1
            vehicles.append(v)
    vals = {}
    for qq in set(ins.q[v] for v in vehicles):
        row = [None] * full
        row[0] = 0
        g = P.g[qq]
        for mask in range(1, full):
            if closed[mask] >= INF:
                continue
            bit = mask & -mask
            k = bit.bit_length() - 1
            pr = row[mask ^ bit]
            if pr is not None and g[k] is not None:
                row[mask] = pr + g[k]
        vals[qq] = row
    layer = {0: 0}
    hist = []
    for v in vehicles:
        row = vals[ins.q[v]]
        nxt = {}
        back = {}
        for mask, val in layer.items():
            rest = (full - 1) ^ mask
            sub = rest
            while True:
                x = row[sub]
                if x is not None:
                    u = mask | sub
                    if u not in nxt or val + x > nxt[u]:
                        nxt[u] = val + x
                        back[u] = (mask, sub)
                if sub == 0:
                    break
                sub = (sub - 1) & rest
        layer = nxt
        hist.append(back)
    feas = [mk for mk in layer if mk & req == req]
    if not feas:
        return None
    mask = max(feas, key=lambda mk: (layer[mk], -mk))
    seqs = [[] for _ in range(ins.C)]
    for v, back in zip(reversed(vehicles), reversed(hist)):
        prev, sub = back[mask]
        mask = prev
        if not sub:
            continue
        o = last[sub]
        seq = []
        m2 = sub
        while o != -1:
            seq.append(o)
            _, p = H[m2][o]
            m2 ^= 1 << (o >> 1)
            o = p
        seqs[v] = list(reversed(seq))
    return seqs


# --------------------------------------------------------- materialisation --
def materialise(P: Problem, seqs):
    """Turn task sequences into junction walks; returns list of (nodes, streets)."""
    ins = P.ins
    D = P.dist
    dep = ins.depot
    walks = []
    for seq in seqs:
        nodes, streets = [dep], []
        cur = dep
        for o in seq:
            pn, ps = D.path(cur, P.st[o])
            nodes.extend(pn[1:])
            streets.extend(ps)
            nodes.append(P.en[o])
            streets.append(P.street[o >> 1])
            cur = P.en[o]
        pn, ps = D.path(cur, dep)
        nodes.extend(pn[1:])
        streets.extend(ps)
        walks.append((nodes, streets))
    return walks


def assign_cleaning(P: Problem, walks):
    """Optimal cleaning for fixed walks: best traversing vehicle per street."""
    ins, obj = P.ins, P.obj
    owner = {}
    for v, (_, streets) in enumerate(walks):
        row = obj.gain[ins.q[v]]
        for j in set(streets):
            x = row[j]
            if x is None:
                continue
            key = (x, -ins.q[v], -v)
            if j not in owner or key > owner[j]:
                owner[j] = key
    cleaned = [[] for _ in walks]
    for j in sorted(owner):
        x, _, nv = owner[j]
        if ins.cat[j] == "M" or x > 0:
            cleaned[-nv].append(j)
    return cleaned


def evaluate(ins: Instance, obj: Objective, walks, cleaned):
    """Official rules. Returns (errors, value)."""
    errors = []
    T, dep = ins.T, ins.depot
    done = set()
    value = 0
    for v, (nodes, streets) in enumerate(walks):
        if not nodes or nodes[0] != dep or nodes[-1] != dep:
            errors.append(f"vehicle {v}: does not start/end at depot")
        if len(streets) != len(nodes) - 1:
            errors.append(f"vehicle {v}: step count")
        total = 0
        trav = set()
        for i, j in enumerate(streets):
            u, w = nodes[i], nodes[i + 1]
            ok = (ins.a[j], ins.b[j]) == (u, w) or (ins.dir[j] == 2 and (ins.b[j], ins.a[j]) == (u, w))
            if not ok:
                errors.append(f"vehicle {v}: illegal move {u}->{w} on {j}")
            total += ins.t[j]
            trav.add(j)
        if total > T:
            errors.append(f"vehicle {v}: time {total} > {T}")
        for j in cleaned[v]:
            if j not in trav:
                errors.append(f"vehicle {v}: cleans untraversed {j}")
            if ins.cat[j] == "C":
                errors.append(f"vehicle {v}: cleans connector {j}")
            if ins.q[v] < ins.R[j]:
                errors.append(f"vehicle {v}: capacity too low for {j}")
            if j in done:
                errors.append(f"street {j} cleaned twice")
            done.add(j)
            g = obj.gain[ins.q[v]][j]
            value += g if g is not None else 0
    miss = [j for j in range(ins.m) if ins.cat[j] == "M" and j not in done]
    if miss:
        errors.append(f"{len(miss)} mandatory streets not cleaned")
    # unique junction pair -> street mapping (validator infers streets from pairs)
    return errors, value


def unambiguous(ins: Instance):
    seen = set()
    for j in range(ins.m):
        key = (min(ins.a[j], ins.b[j]), max(ins.a[j], ins.b[j]))
        if key in seen:
            return False
        seen.add(key)
    return True


def write_solution(path, walks, cleaned):
    lines = [str(len(walks))]
    for (nodes, streets), cl in zip(walks, cleaned):
        lines.append(str(len(streets)))
        lines.append(" ".join(map(str, nodes)))
        lines.append(" ".join(map(str, cl)))
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


# ----------------------------------------------------------- post-process --
def walk_value(P: Problem, seqs):
    walks = materialise(P, seqs)
    cl = assign_cleaning(P, walks)
    err, value = evaluate(P.ins, P.obj, walks, cl)
    return (not err), value, walks, cl


def post_process(P: Problem, S: Search, log):
    """Drop services that another walk already cleans for free, then refill.

    A service of street j in route r is redundant when some other route r2
    traverses j anyway and r2 may clean it with at least the same gain. The
    freed time is then offered to absent optional tasks. Every step is
    verified on the materialised walks, so a change is kept only if the
    exact score does not decrease.
    """
    ok, value, walks, _ = walk_value(P, [list(r) for r in S.routes])
    if not ok:
        return
    ins = P.ins
    free = set()
    for _ in range(4):
        trav = [set(st) for _, st in walks]
        changed = False
        for r in range(S.C):
            keep, drop = [], []
            for o in S.routes[r]:
                k = o >> 1
                j = P.street[k]
                mine = P.g[ins.q[r]][k]
                covered = False
                for r2 in range(S.C):
                    if r2 != r and j in trav[r2]:
                        g2 = P.obj.gain[ins.q[r2]][j]
                        if g2 is not None and g2 >= mine:
                            covered = True
                            break
                (drop if covered else keep).append(o)
            if not drop:
                continue
            old = S.routes[r]
            S.routes[r] = keep
            S._rebuild(r)
            for o in drop:
                S.where[o >> 1] = -1
            ok2, v2, w2, _ = walk_value(P, [list(x) for x in S.routes])
            if ok2 and v2 >= value:
                value, walks = v2, w2
                trav = [set(st) for _, st in walks]
                for o in drop:
                    free.add(o >> 1)
                changed = True
            else:
                S.routes[r] = old
                S._rebuild(r)
        # refill: tasks cleaned for free must not be inserted again
        saved = [list(x) for x in S.routes]
        S.blocked = free
        S.fill()
        S.blocked = set()
        ok2, v2, w2, _ = walk_value(P, [list(x) for x in S.routes])
        if ok2 and v2 > value:
            value, walks = v2, w2
            changed = True
        elif ok2 and v2 == value:
            walks = w2
        else:
            S.set_routes(saved)
        log(f"post: free-cleaned {len(free)} services, score={P.obj.score(value):.6f}")
        if not changed:
            break


# -------------------------------------------------------------- checkpoint --
class Checkpoint:
    """Keeps the best valid solution on disk at all times.

    Every improvement is written atomically (temporary file + os.replace), so
    the output file is never half-written. A valid solution already in the
    file (from an earlier run) is only ever replaced by a strictly better one.
    """

    def __init__(self, path, ins, obj, log):
        self.path, self.ins, self.obj, self.log = path, ins, obj, log
        self.best = None          # value of the solution on disk
        self.pending = None       # (P, seqs) newer than the file, not yet written
        if path is not None:
            try:
                walks, cl = read_solution(ins, path)
                err, value = evaluate(ins, obj, walks, cl)
                if not err:
                    self.best = value
                    log(f"checkpoint: existing valid solution in {path} "
                        f"(score {obj.score(value):.9f}) is kept unless beaten")
            except (OSError, ValueError, IndexError):
                pass

    def offer(self, walks, cl, value, label=""):
        if self.path is None or (self.best is not None and value <= self.best):
            return False
        import os
        tmp = self.path + ".tmp"
        write_solution(tmp, walks, cl)
        os.replace(tmp, self.path)
        self.best = value
        self.log(f"checkpoint: saved {label} score={self.obj.score(value):.9f} -> {self.path}")
        return True

    def flush(self):
        if self.pending is None:
            return
        P, seqs, label = self.pending
        self.pending = None
        walks = materialise(P, seqs)
        cl = assign_cleaning(P, walks)
        err, value = evaluate(P.ins, P.obj, walks, cl)
        if not err:
            self.offer(walks, cl, value, label)


def read_solution(ins: Instance, path):
    """Parse a submission file into (walks, cleaned)."""
    edge = {}
    for j in range(ins.m):
        edge[(ins.a[j], ins.b[j])] = j
        if ins.dir[j] == 2:
            edge[(ins.b[j], ins.a[j])] = j
    with open(path, encoding="ascii") as fh:
        lines = fh.read().split("\n")
    count = int(lines[0])
    if count != ins.C:
        raise ValueError("vehicle count")
    walks, cleaned, row = [], [], 1
    for _ in range(count):
        n = int(lines[row])
        nodes = list(map(int, lines[row + 1].split()))
        cl = list(map(int, lines[row + 2].split()))
        if len(nodes) != n + 1:
            raise ValueError("step count")
        streets = [edge[(u, w)] for u, w in zip(nodes, nodes[1:])]
        walks.append((nodes, streets))
        cleaned.append(cl)
        row += 3
    return walks, cleaned


# ------------------------------------------------------------------- solve --
def solve(text: str, log=None, output=None):
    if log is None:
        def log(msg):
            pass
    ins = Instance(text)
    obj = Objective(ins)
    cp = Checkpoint(output, ins, obj, log)
    global ACTIVE_CHECKPOINT
    ACTIVE_CHECKPOINT = cp
    P = Problem(ins, obj, log)
    ub = obj.score(upper_bound(P))
    log(f"N={ins.n} M={ins.m} C={ins.C} T={ins.T} alpha={ins.alpha_text} "
        f"fleet={''.join(sorted(set(ins.fleet)))} tasks={P.k} "
        f"(mandatory {sum(P.mand)}) upper bound={ub:.6f}")
    if P.impossible:
        log(f"WARNING: {len(P.impossible)} mandatory streets cannot be served by any vehicle "
            f"within T: no valid solution exists")
    if not unambiguous(ins):
        log("WARNING: two streets join the same junction pair; the submission format is ambiguous")

    candidates = []
    best_seqs = [None]

    def finish(seqs, label):
        walks = materialise(P, seqs)
        cl = assign_cleaning(P, walks)
        err, value = evaluate(ins, obj, walks, cl)
        candidates.append((not err, value, label, walks, cl, err))
        if best_seqs[0] is None or (not err, value) > best_seqs[0][:2]:
            best_seqs[0] = (not err, value, [list(r) for r in seqs])
        if not err:
            cp.offer(walks, cl, value, label)
        log(f"{label}: {'valid' if not err else 'INVALID (' + err[0] + ')'} "
            f"score={obj.score(value):.6f}")

    # ---- tiny instances: exact
    if P.k <= 12 and not P.impossible:
        n_veh = sum(min(ins.q.count(qq), P.k) for qq in set(ins.q))
        if n_veh * 3 ** P.k <= 3_000_000:
            seqs = exact_small(P, log)
            if seqs is not None:
                finish(seqs, "exact DP")
                if candidates[-1][0]:
                    return pick(candidates, obj, ub, log, proved=True)

    S = Search(P, log)
    S.checkpoint = cp
    useful = list(range(P.k))
    mand = [k for k in useful if P.mand[k]]
    opt = [k for k in useful if not P.mand[k]]
    # ---- mixed fleet: each class of vehicles serves exactly the streets whose
    # requirement equals its capacity (no water waste); one tour + Split per class
    class_init = None
    if len(set(ins.q)) > 1:
        seqs = [[] for _ in range(ins.C)]
        for qq in sorted(set(ins.q), reverse=True):
            tasks = [k for k in useful if ins.R[P.street[k]] == qq and P.g[qq][k] is not None]
            vs = [v for v in range(ins.C) if ins.q[v] == qq]
            if not tasks:
                continue
            res = split(P, nn_tour(P, tasks), vs)
            if res is None:
                log(f"class split q={qq}: no split covers every mandatory street of the class")
                continue
            for v, r in res[1].items():
                seqs[v] = [o for o in r if P.g[ins.q[v]][o >> 1] is not None]
        S.set_routes(seqs)
        S.fill()
        class_init = (S.key(), [list(r) for r in S.routes])
        log(f"class split: value={obj.score(-class_init[0][1]):.6f} absent M={class_init[0][0]} "
            f"time={class_init[0][2]}")
        finish([list(r) for r in S.routes], "class split")
        if class_init[0][0] == 0 and -class_init[0][1] >= upper_bound(P):
            return pick(candidates, obj, ub, log)
    # ---- construction: tours x fleet orders -> Split
    tours = []
    tours.append(("NN all", nn_tour(P, useful)))
    if opt and mand:
        t1 = nn_tour(P, mand)
        end = P.en[t1[-1]] if t1 else ins.depot
        tours.append(("NN mand+opt", t1 + nn_tour(P, opt, end)))
    if len(set(ins.q)) > 1:
        cls = []
        cur = ins.depot
        for lvl in (30, 20, 10):
            part = [k for k in mand if ins.R[P.street[k]] == lvl]
            t = nn_tour(P, part, cur)
            cls += t
            if t:
                cur = P.en[t[-1]]
        cls += nn_tour(P, opt, cur)
        tours.append(("NN class", cls))
    orders = [sorted(range(ins.C), key=lambda v: (-ins.q[v], v))]
    if len(set(ins.q)) > 1:
        orders.append(sorted(range(ins.C), key=lambda v: (ins.q[v], v)))
    best_init = class_init
    for name, tour in tours:
        if len(tour) < P.k:
            log(f"{name}: tour misses {P.k - len(tour)} tasks")
        for order in orders:
            res = split(P, tour, order)
            if res is None:
                log(f"split({name}): no split covers every mandatory street")
                continue
            value, routes = res
            # tasks a vehicle can only drive through become absent (re-inserted later)
            seqs = [[o for o in routes.get(v, []) if P.g[ins.q[v]][o >> 1] is not None]
                    for v in range(ins.C)]
            S.set_routes(seqs)
            S.fill()
            key = S.key()
            log(f"split({name}): value={obj.score(-key[1]):.6f} absent M={key[0]} time={key[2]}")
            if best_init is None or key < best_init[0]:
                best_init = (key, [list(r) for r in S.routes])
    if best_init is None:
        # no split works: greedy insertion from empty routes
        S.set_routes([[] for _ in range(ins.C)])
        S.fill(full_scan=True)
        best_init = (S.key(), [list(r) for r in S.routes])
        log(f"insertion start: absent M={best_init[0][0]}")
    S.set_routes(best_init[1])
    finish([list(r) for r in S.routes], "construction")

    # ---- improvement (deterministic local search only)
    ubv = upper_bound(P)
    if best_init[0][0] > 0:
        # mandatory streets first: rebuild with mandatory tasks only, insert the
        # missing ones at their cheapest feasible positions, then add optional ones
        S.set_routes([[o for o in r if P.mand[o >> 1]] for r in best_init[1]])
        S.fill_mandatory()
        S.fill()
        finish([list(r) for r in S.routes], "mandatory repair")
    if S.key()[0] > 0 or -S.key()[1] < ubv:
        if S.polish():
            S.fill()
            finish([list(r) for r in S.routes], "route polish")
        post_process(P, S, log)
        finish([list(r) for r in S.routes], "post-processed")
    return pick(candidates, obj, ub, log)


def pick(candidates, obj, ub, log, proved=False):
    best = max(candidates, key=lambda c: (c[0], c[1]))
    ok, value, label, walks, cl, err = best
    sc = obj.score(value)
    opt = proved or (ok and abs(sc - ub) < 1e-12)
    log(f"BEST: {label} score={sc:.9f} valid={ok} upper bound={ub:.9f}"
        + (" (proven optimal)" if opt and ok else ""))
    return walks, cl, ok, sc


def main(argv):
    args = []
    i = 1
    while i < len(argv):
        a = argv[i]
        if not a.startswith("--"):
            args.append(a)
        i += 1
    quiet = "--quiet" in argv
    if len(args) < 1:
        print(__doc__)
        return 2
    src = args[0]
    dst = args[1] if len(args) > 1 else src.rsplit(".", 1)[0] + ".solution.txt"
    with open(src, encoding="ascii") as fh:
        text = fh.read()

    def log(msg):
        if not quiet:
            print(msg, file=sys.stderr, flush=True)

    global ACTIVE_CHECKPOINT
    try:
        walks, cl, ok, sc = solve(text, log, output=dst)
    except KeyboardInterrupt:
        cp = ACTIVE_CHECKPOINT
        if cp is not None:
            cp.flush()
            if cp.best is not None:
                log(f"interrupted: best valid solution so far is in {dst} "
                    f"(score {cp.obj.score(cp.best):.9f})")
                return 0
        log("interrupted before any valid solution was found")
        return 1
    import os
    if ok:
        # the checkpoint already holds the best valid solution (never worse than before)
        log(f"done: {dst} holds the best valid solution "
            f"(this run {sc:.9f}, file {ACTIVE_CHECKPOINT.obj.score(ACTIVE_CHECKPOINT.best):.9f})")
        return 0
    if ACTIVE_CHECKPOINT is not None and ACTIVE_CHECKPOINT.best is not None:
        log(f"no valid solution this run; {dst} keeps the earlier valid solution")
        return 0
    write_solution(dst, walks, cl)
    log(f"written {dst} (INVALID best effort, score {sc:.9f}): no valid plan found")
    return 1


ACTIVE_CHECKPOINT = None


if __name__ == "__main__":
    sys.exit(main(sys.argv))
