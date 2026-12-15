
import numpy as np
import math
from numba import njit
import os

# costsurface_numba.py
#
# Fast raster accumulated-cost surface using Numba.
#
# Features
# --------
# - D8 / D16 / knight support
# - flat-index raster traversal
# - binary min-heap implemented in arrays
# - no Python object allocations in hot loops
# - on-the-fly edge weights (GRASS-style)
# - predecessor directions stored
#


# quantisation
Q = 1000000

W1 = Q
W2 = 1414214
W5 = 2236068

# ============================================================
# Direction sets
# ============================================================

def directions (knights_move = False):
    dirs = np.array([
    (-1,  0),
    (-1,  1),
    ( 0,  1),
    ( 1,  1),
    ( 1,  0),
    ( 1, -1),
    ( 0, -1),
    (-1, -1)], dtype=np.int32)

    weights = np.array([
    1.0, 
    math.sqrt(2.0),
    1.0,
    math.sqrt(2.0),
    1.0,
    math.sqrt(2.0),
    1.0,
    math.sqrt(2.0)], dtype=np.float32)

    if knights_move:
        knight_dirs = np.array([
        (-2, -1), (-2, 1),
        (-1, 2), (1, 2),
        (2, 1), (2, -1),
        (1, -2), (-1, -2)
        ], dtype=np.int32)

        dirs = np.concatenate((dirs, knight_dirs))

        knight_weights = np.full(
            8, math.sqrt(5.0), dtype=np.float32)

        weights = np.concatenate((weights, knight_weights))
    return dirs, weights

# ============================================================
# Binary heap
# ============================================================

@njit(inline="always")
def heap_push(heap_d, heap_i, size, d, idx):

    i = size
    size += 1

    while i > 0:
        p = (i - 1) >> 1

        if heap_d[p] <= d:
            break

        heap_d[i] = heap_d[p]
        heap_i[i] = heap_i[p]

        i = p

    heap_d[i] = d
    heap_i[i] = idx

    return size


@njit(inline="always")
def heap_pop(heap_d, heap_i, size):

    out_d = heap_d[0]
    out_i = heap_i[0]

    size -= 1

    if size == 0:
        return out_d, out_i, size

    d = heap_d[size]
    idx = heap_i[size]

    i = 0

    while True:

        l = (i << 1) + 1
        r = l + 1

        if l >= size:
            break

        c = l

        if r < size and heap_d[r] < heap_d[l]:
            c = r

        if heap_d[c] >= d:
            break

        heap_d[i] = heap_d[c]
        heap_i[i] = heap_i[c]

        i = c

    heap_d[i] = d
    heap_i[i] = idx

    return out_d, out_i, size

# ============================================================
# Dijkstra accumulated cost
# ============================================================
@njit(cache=True)
def accumulated_cost_surface(
    cost,
    starts,
    dirs,
    weights):
    """
    Multi-source Dijkstra cost accumulation.
    Costs must be positive (zero is allowed but should not be used)
    NoData (unvisited) = 1e30

    Returns
    -------
    acc : float32(H,W)
        Minimum accumulated cost to nearest source.

    prev_dir : int16(H,W)
        Backtrace direction.

    source_map : int32(H,W)
        Index of closest source cell.
    """

    H, W = cost.shape
    N = H * W
    K = dirs.shape[0]
    S = starts.shape[0]

    INF = 1e30

    acc = np.full(N, INF, dtype=np.float32)
    visited = np.zeros(N, dtype=np.uint8)
    prev_dir = np.full(N, -1, dtype=np.int16)

    # source attribution (-1 = none)
    source_map = np.full(N, -1, dtype=np.int32)

    # --------------------------------------------------------
    # heap (fixed upper bound)
    # --------------------------------------------------------

    heap_cap = N

    heap_d = np.empty(heap_cap, dtype=np.float32)
    heap_i = np.empty(heap_cap, dtype=np.int32)
    heap_s = np.empty(heap_cap, dtype=np.int32)  # source id per node
    
    # optimisation to reduce heap size
    in_heap = np.zeros(N, dtype=np.uint8)

    heap_size = 0

    # --------------------------------------------------------
    # init multiple sources
    # --------------------------------------------------------

    for s in range(S):

        r = starts[s, 0]
        c = starts[s, 1]

        idx = r * W + c

        acc[idx] = 0.0
        source_map[idx] = s

        heap_d[heap_size] = 0.0
        heap_i[heap_size] = idx
        heap_s[heap_size] = s
        heap_size += 1
        
        in_heap [idx]=1 #tracking

    # heapify (simple O(S log S) insertion)
    i = heap_size // 2
    while i >= 0:
        j = i
        while True:
            l = 2 * j + 1
            r = l + 1

            if l >= heap_size:
                break

            m = l
            if r < heap_size and heap_d[r] < heap_d[l]:
                m = r

            if heap_d[j] <= heap_d[m]:
                break

            # swap
            td = heap_d[j]; heap_d[j] = heap_d[m]; heap_d[m] = td
            ti = heap_i[j]; heap_i[j] = heap_i[m]; heap_i[m] = ti
            ts = heap_s[j]; heap_s[j] = heap_s[m]; heap_s[m] = ts

            j = m

        i -= 1

    # --------------------------------------------------------
    # main loop
    # --------------------------------------------------------

    while heap_size > 0:

        # pop
        dcur = heap_d[0]
        idx = heap_i[0]
        src = heap_s[0]

        heap_size -= 1

        heap_d[0] = heap_d[heap_size]
        heap_i[0] = heap_i[heap_size]
        heap_s[0] = heap_s[heap_size]

        # heap down
        i = 0
        while True:

            l = 2 * i + 1
            r = l + 1

            if l >= heap_size:
                break

            m = l
            if r < heap_size and heap_d[r] < heap_d[l]:
                m = r

            if heap_d[i] <= heap_d[m]:
                break

            td = heap_d[i]; heap_d[i] = heap_d[m]; heap_d[m] = td
            ti = heap_i[i]; heap_i[i] = heap_i[m]; heap_i[m] = ti
            ts = heap_s[i]; heap_s[i] = heap_s[m]; heap_s[m] = ts

            i = m

        if visited[idx]:
            continue
        if dcur > acc[idx]:          # ← stale entry, a better path was already found
            continue
        visited[idx] = 1
        
        in_heap[idx] = 0  # double tracking

        r = idx // W
        c = idx - r * W

        base = cost[r, c]
        
        #NO data handling ==> negative cost
        if base < 0 : 
            continue
        
        for k in range(K):

            rr = r + dirs[k, 0]
            cc = c + dirs[k, 1]

            if rr < 0 or rr >= H:
                continue
            if cc < 0 or cc >= W:
                continue
            
            neighbour = cost[rr, cc]
            if neighbour < 0: # negative costs exit
                continue

            nidx = rr * W + cc

            if visited[nidx]:
                continue

            step = (base + neighbour) * 0.5 * weights[k]
            nd = dcur + step

            if nd < acc[nidx]:
                acc[nidx] = nd
                prev_dir[nidx] = k
                source_map[nidx] = src
            
                if not in_heap[nidx]:     # ← only push if not already queued
                    in_heap[nidx] = 1
                    heap_d[heap_size] = nd
                    heap_i[heap_size] = nidx
                    heap_s[heap_size] = src
                    heap_size += 1

                    # up-heap
                    j = heap_size - 1
                    while j > 0:
                        p = (j - 1) // 2
                        if heap_d[p] <= heap_d[j]:
                            break
    
                        td = heap_d[p]; heap_d[p] = heap_d[j]; heap_d[j] = td
                        ti = heap_i[p]; heap_i[p] = heap_i[j]; heap_i[j] = ti
                        ts = heap_s[p]; heap_s[p] = heap_s[j]; heap_s[j] = ts
    
                        j = p

    return (
        acc.reshape(H, W),
        prev_dir.reshape(H, W),
        source_map.reshape(H, W)
    )


@njit(cache=True)
def backtrack_path(
    prev_dir,
    end_r,
    end_c,
    dirs):
    """
    Reconstruct least-cost path from endpoint to source.

    Parameters
    ----------
    end_r, end_c : int
        Target cell coordinates.

    prev_dir : int16(H,W)
        Direction matrix returned by accumulated_cost_surface.

    dirs : int32(K,2)
        Direction offsets used during propagation.

    Returns
    -------
    path : int32(N,2)
        Path coordinates from end -> source.
    """

    H, W = prev_dir.shape

    # worst case upper bound
    max_len = H * W

    path = np.empty((max_len, 2), dtype=np.int32)

    r = end_r
    c = end_c

    n = 0
    
    while True:

        path[n, 0] = r
        path[n, 1] = c
        n += 1

        k = prev_dir[r, c] 
     #   k = (k+4)%8 #reverse direction
        # reached source
        if k < 0:
            break

        # move backward
        r -= dirs[k, 0]
        c -= dirs[k, 1]
        
        if n > max_len: break
       
    return path[:n]


@njit(cache=True)
def accumulate_to_center(traceback, dirs):
    """
    PROBLEM : knight's move can cross NODATA !
    
    Accumulate upstream cell counts toward sinks using topological sort.
    
    traceback : 2-D int array, values 0-7 = D8 direction index, -1 = sink/nodata
    dirs      : shape (8, 2) int array, dirs[k] = (dr, dc) for direction k
    returns   : acc, same shape as traceback, acc[r,c] = number of cells
                draining through (r,c), including itself
    """

    H, W = traceback.shape

    # ── 0. Reverse direction: traceback encodes propagation away from sink,
    #        so the downstream neighbour is in the OPPOSITE direction ───────────
    # Opposite of direction k is (k + 4) % 8  (works for all standard D8 codes)
    
    # ── 1. Compute in-degree ───────────────────────────────────────────────────
    in_deg = np.zeros((H, W), dtype=np.int32)
    for r in range(H):
        for c in range(W):
            k = traceback[r, c]
            if k < 0:
                continue
            
            """
            k_rev = (k + 4) % 8                  # ← reversed direction
            nr = r + dirs[k_rev, 0]
            nc = c + dirs[k_rev, 1]
            """
            nr = r - dirs[k, 0] # new approach
            nc = c - dirs[k, 1]

            if 0 <= nr < H and 0 <= nc < W:
                in_deg[nr, nc] += 1

    # ── 2. Seed queue with headwaters (in-degree == 0) ────────────────────────
    acc   = np.ones((H, W), dtype=np.int32)
    queue = np.empty(H * W, dtype=np.int32)
    head  = 0
    tail  = 0

    for r in range(H):
        for c in range(W):
            if in_deg[r, c] == 0:
                queue[tail] = r * W + c
                tail += 1

    # ── 3. Topological propagation ────────────────────────────────────────────
    while head < tail:
        idx   = queue[head]
        head += 1
        r = idx // W
        c = idx  % W

        k = traceback[r, c]
        if k < 0:
            continue
        """
        k_rev = (k + 4) % 8                      # ← same reversal
        nr = r + dirs[k_rev, 0]
        nc = c + dirs[k_rev, 1]
        """
        nr = r - dirs[k, 0] # new approach
        nc = c - dirs[k, 1]
        
        if not (0 <= nr < H and 0 <= nc < W):
            continue

        acc[nr, nc]     += acc[r, c]
        in_deg[nr, nc]  -= 1
        if in_deg[nr, nc] == 0:
            queue[tail] = nr * W + nc
            tail += 1

    return acc

# ============ TODO : SMALL LABEL FIRST ALGO =================
# cheaper and faster than binary heap
# deterministic (?) for double paths

@njit(cache=True)
def lcp_slf(cost, starts, dirs, weights):
    H, W = cost.shape
    N = H * W
    INF = np.float32(1e30)

    acc     = np.full(N, INF, dtype=np.float32)
    visited = np.zeros(N, dtype=np.uint8)
    prev_dir = np.full(N, -1, dtype=np.int16)
    source_map = np.full(N, -1, dtype=np.int32)

    # deque as circular buffer
    deque   = np.empty(N, dtype=np.int32)
    dhead   = 0
    dtail   = 0
    dsize   = 0

    # init sources
    for s in range(starts.shape[0]):
        r = starts[s, 0]
        c = starts[s, 1]
        idx = r * W + c
        acc[idx] = 0.0
        source_map[idx] = s
        deque[dtail] = idx
        dtail = (dtail + 1) % N
        dsize += 1

    while dsize > 0:

        # pop front
        idx = deque[dhead]
        dhead = (dhead + 1) % N
        dsize -= 1

        if visited[idx]:
            continue

        visited[idx] = 1
        dcur = acc[idx]
        src  = source_map[idx]

        r = idx // W
        c = idx  % W
        base = cost[r, c]
        if base < 0:
            continue

        for k in range(dirs.shape[0]):
            rr = r + dirs[k, 0]
            cc = c + dirs[k, 1]
            if rr < 0 or rr >= H or cc < 0 or cc >= W:
                continue
            neighbour = cost[rr, cc]
            if neighbour < 0:
                continue
            nidx = rr * W + cc
            if visited[nidx]:
                continue

            step = (base + neighbour) * np.float32(0.5) * weights[k]
            nd   = dcur + step

            if nd < acc[nidx]:
                acc[nidx]      = nd
                prev_dir[nidx] = k
                source_map[nidx] = src

                # SLF: push front if cheaper than current front, else back
                if dsize == 0 or nd < acc[deque[dhead]]:
                    dhead = (dhead - 1) % N     # push front
                    deque[dhead] = nidx
                else:
                    deque[dtail] = nidx         # push back
                    dtail = (dtail + 1) % N
                dsize += 1

    return (
        acc.reshape(H, W),
        prev_dir.reshape(H, W),
        source_map.reshape(H, W)
    )

# ============================================================
# Convenience wrappers
# ============================================================

def accumulated_cost(cost, starts, knights_move = False):
    
    # Checking available memory - to prevent Numba from crashing QGIS
    H, W = cost.shape
    N = H * W

    heap_bytes = N * (4 + 4 + 4 + 1)  # heap_d + heap_i + heap_s + in_heap
    
    stats = os.statvfs('/') if hasattr(os, 'statvfs') else None
    if stats:
       available = stats.f_frsize * stats.f_bavail
    else:
       # Windows fallback
       import ctypes
       mem = ctypes.c_ulonglong(0)
       ctypes.windll.kernel32.GetPhysicallyInstalledSystemMemory(
           ctypes.byref(mem))
       available = mem.value * 1024

    if heap_bytes > available * 0.8:
        raise MemoryError(
            f"Window too large: the algorithm needs {heap_bytes/1e9:.1f} GB, "
            f"only {available/1e9:.1f} GB available."
        )
    # Much  better : preallocate oputside Numba
    # and see if Numpy complains
   # try: 
        # heap_d  = np.empty(N, dtype=np.float32)
        # heap_i  = np.empty(N, dtype=np.int32)
        # heap_s  = np.empty(N, dtype=np.int32)
        # in_heap = np.zeros(N, dtype=np.uint8)   # zeros, not empty
        
    # except MemoryError:
    #     raise MemoryError(
    #     f"Window too large ({H}×{W}, {N*13/1e9:.1f} GB needed). "
    #     "Reduce the analysis window size.")
    
    return accumulated_cost_surface(
        np.asarray(cost, dtype=np.float32),
        # ensure a 2D list 
        np.reshape(starts, (-1, 2)).astype(int),
        *directions(knights_move))

def backtrack ( traceback, departure, knights_move = False):
    return backtrack_path(traceback, *departure ,  
                           directions(knights_move)[0])

def drainage (traceback, knights_move=False):
    return (accumulate_to_center(
                traceback, directions (knights_move)[0]))
