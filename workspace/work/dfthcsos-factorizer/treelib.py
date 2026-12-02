"""Givens-tree utilities: Huffman partition trees that minimise weighted rounding sensitivity."""
import heapq, itertools
import numpy as np

def tree_angles(vectors, edges):
    u = np.array(vectors, dtype=np.float64, ndmin=2)
    u = u / np.linalg.norm(u, axis=1, keepdims=True)
    M, N = u.shape
    theta = np.zeros((M, N - 1))
    for index in range(N - 2, -1, -1):
        p, c = edges[index]
        theta[:, index] = np.arctan2(u[:, c], u[:, p])
        u[:, p] = np.hypot(u[:, p], u[:, c]); u[:, c] = 0.0
    return np.mod(theta / np.pi, 2.0)

def decode(theta_over_pi, edges):
    M, A = theta_over_pi.shape
    v = np.zeros((M, A + 1)); v[:, 0] = 1
    for t, (p, c) in enumerate(edges):
        a, b = v[:, p].copy(), v[:, c].copy()
        th = np.pi * theta_over_pi[:, t]
        v[:, p] = np.cos(th) * a - np.sin(th) * b
        v[:, c] = np.sin(th) * a + np.cos(th) * b
    return v

def sensitivity(vectors, edges, weights=None):
    """sum_rows weight * sum_t r_t^2, r_t = amplitude norm on the parent before edge t."""
    u = np.array(vectors, dtype=np.float64); u /= np.linalg.norm(u, axis=1, keepdims=True)
    wts = np.ones(len(u)) if weights is None else weights
    # undo last to first: before undoing edge t, (u_p,u_c) holds the post-rotation pair, r_t^2 = u_p^2+u_c^2
    tot = 0.0
    for index in range(len(edges) - 1, -1, -1):
        p, c = edges[index]
        r2 = u[:, p] ** 2 + u[:, c] ** 2
        tot += float(wts @ r2)
        u[:, p] = np.sqrt(r2); u[:, c] = 0
    return tot

def partition_to_edges(node, root_holder):
    """node: leaf int or (left, right). Emit edges so that the holder of each set splits it."""
    edges = []
    def members(n):
        return [n] if isinstance(n, (int, np.integer)) else members(n[0]) + members(n[1])
    def rec(n, holder):
        if isinstance(n, (int, np.integer)):
            assert n == holder; return
        L, R = n
        mL = members(L)
        if holder in mL:
            keep, give = L, R
        else:
            keep, give = R, L
        newh = pick_holder(give)
        edges.append((holder, newh))
        rec(keep, holder); rec(give, newh)
    # order: the recursion above already emits parents before children (DFS)
    def pick_holder(n):
        # holder of a set = its heaviest member (stays near the top); any member is valid
        return heaviest[id(n)]
    heaviest = {}
    def mark(n):
        if isinstance(n, (int, np.integer)):
            heaviest[id(n)] = int(n); return
        mark(n[0]); mark(n[1])
        heaviest[id(n)] = max(heaviest[id(n[0])], heaviest[id(n[1])], key=lambda i: MASS[i])
    mark(node)
    rec(node, root_holder)
    return np.array(edges, dtype=np.int64)

MASS = None
def huffman_tree(mass, root=0):
    """Huffman binary partition over orbitals, converted to a Givens tree rooted at `root`."""
    global MASS
    MASS = np.asarray(mass, float)
    cnt = itertools.count()
    heap = [(float(m), next(cnt), i) for i, m in enumerate(MASS)]
    heapq.heapify(heap)
    while len(heap) > 1:
        a = heapq.heappop(heap); b = heapq.heappop(heap)
        heapq.heappush(heap, (a[0] + b[0], next(cnt), (a[2], b[2])))
    return partition_to_edges(heap[0][2], root)

def check_tree(edges, n):
    seen = {0}
    for p, c in edges:
        assert p in seen and c not in seen, (p, c); seen.add(int(c))
    assert len(seen) == n
