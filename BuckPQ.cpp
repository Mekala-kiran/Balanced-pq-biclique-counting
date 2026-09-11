#define _CRT_SECURE_NO_WARNINGS

#include <bits/stdc++.h>
#include <sys/resource.h>

using namespace std;

using ll  = long long;
using ull = unsigned long long;

/*
====================================================================
Generalized Balanced (p,q)-Biclique Counting
====================================================================

Input:
    u v sign

Accepted signs:
    1  = positive
    0  = negative
   +1  = positive
   -1  = negative

Usage:
    g++ -O3 -std=c++17 parBuckPQ.cpp -o buck
    ./buck graph.txt p q

IMPORTANT:
    The original BUCKETING mechanism is preserved:

      1. For every canonical p-left tuple U
      2. Build the p-bit sign pattern for each common right vertex
      3. Canonicalize pattern/complement
      4. Count frequency of each bucket
      5. Add C(frequency,q)

The optimizations below only reduce candidates/work before the
bucketing stage; they do not change the bucketing definition.

PRUNING PIPELINE:
    P1. (p,q)-core pruning
    P2. Left 2-hop support pruning: common-right support >= q
    P3. Degree-based canonical orientation
    P4. Root forward-degree pruning
    P5. Candidate forward-degree pruning
    P6. Common-right-neighbor intersection pruning
    P7. Remaining-candidate pruning
    P8. Per-right candidate-size pruning
    P9. Pair-support pruning during combination generation
   P10. Duplicate-safe canonical enumeration

The implementation is CPU based. It is intended as a correctness and
pruning baseline before GPU parallelization.
=========================================

/* ================================================================
   GLOBAL GRAPH DATA
   ================================================================ */

struct EdgeKey {
    int u;
    int v;

    bool operator==(const EdgeKey& other) const {
        return u == other.u && v == other.v;
    }
};

struct EdgeKeyHash {
    size_t operator()(const EdgeKey& e) const noexcept {
        uint64_t x =
            (static_cast<uint64_t>(static_cast<uint32_t>(e.u)) << 32)
            ^ static_cast<uint32_t>(e.v);

        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        x ^= x >> 31;

        return static_cast<size_t>(x);
    }
};

map<ll, int> left_id;
map<ll, int> right_id;

vector<vector<int>> adj;

/*
   Sign is stored in both directions.
*/
unordered_map<EdgeKey, int, EdgeKeyHash> edge_sign;

int nLeft = 0;
int nRight = 0;
int nVertices = 0;
ll nEdges = 0;

/* ================================================================
   STATISTICS
   ================================================================ */

struct Stats {
    uint64_t coreRemovedLeft  = 0;
    uint64_t coreRemovedRight = 0;
    uint64_t coreRemovedEdges = 0;

    uint64_t twoHopEdges = 0;

    uint64_t rootsRejectedDegree = 0;
    uint64_t rootsRejectedForward = 0;

    uint64_t rightCandidatesRejected = 0;
    uint64_t combinationsRejectedSupport = 0;

    uint64_t completeLeftTuples = 0;
    uint64_t bucketEntries = 0;
};

Stats stats;

/* ================================================================
   MEMORY
   ================================================================ */

ll getMemoryUse()
{
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);

    // Linux: ru_maxrss is KB.
    return usage.ru_maxrss;
}

/* ================================================================
   BINOMIAL COEFFICIENT
   ================================================================ */

ll nChooseK(ll n, int k)
{
    if (k < 0 || n < k)
        return 0;

    if (k == 0)
        return 1;

    if (k > n - k)
        k = static_cast<int>(n - k);

    __int128 result = 1;

    for (int i = 1; i <= k; ++i) {
        result = result * (n - i + 1) / i;

        if (result > numeric_limits<ll>::max()) {
            cerr << "WARNING: C(" << n << "," << k
                 << ") overflows signed long long.\n";
            return numeric_limits<ll>::max();
        }
    }

    return static_cast<ll>(result);
}

/* ================================================================
   EDGE SIGN LOOKUP
   ================================================================ */

inline int get_edge_sign(int u, int v)
{
    auto it = edge_sign.find({u, v});

    if (it == edge_sign.end()) {
        cerr << "ERROR: edge sign not found for edge "
             << u << " " << v << "\n";
        exit(EXIT_FAILURE);
    }

    return it->second;
}

/* ================================================================
   GRAPH READING
   ================================================================ */

void read_the_graph(const string& filename)
{
    ifstream in(filename);

    if (!in) {
        cerr << "ERROR: Cannot open input file: "
             << filename << "\n";
        exit(EXIT_FAILURE);
    }

    vector<tuple<ll, ll, int>> edges;

    ll uOriginal, vOriginal;
    int sign;

    while (in >> uOriginal >> vOriginal >> sign) {

        int normalizedSign;

        if (sign == -1)
            normalizedSign = 0;
        else
            normalizedSign = (sign != 0 ? 1 : 0);

        edges.emplace_back(
            uOriginal,
            vOriginal,
            normalizedSign
        );

        left_id[uOriginal] = -1;
        right_id[vOriginal] = -1;
    }

    in.close();

    nLeft = 0;

    for (auto& x : left_id)
        x.second = nLeft++;

    nRight = 0;

    for (auto& x : right_id) {
        x.second = nLeft + nRight;
        nRight++;
    }

    nVertices = nLeft + nRight;

    adj.assign(nVertices, vector<int>());

    nEdges = 0;

    for (const auto& e : edges) {

        ll uOrig, vOrig;
        int s;

        tie(uOrig, vOrig, s) = e;

        int u = left_id[uOrig];
        int v = right_id[vOrig];

        adj[u].push_back(v);
        adj[v].push_back(u);

        edge_sign[{u, v}] = s;
        edge_sign[{v, u}] = s;

        ++nEdges;
    }

    for (auto& list : adj)
        sort(list.begin(), list.end());

    cout << "--------------------------------------------------\n";
    cout << "Input graph : " << filename << "\n";
    cout << "Left vertices  : " << nLeft << "\n";
    cout << "Right vertices : " << nRight << "\n";
    cout << "Total vertices : " << nVertices << "\n";
    cout << "Edges          : " << nEdges << "\n";
    cout << "--------------------------------------------------\n";
}

/* ================================================================
   DEGREE-BASED ORDERING
       degree(w) > degree(u)
   or
       degree(w) == degree(u) && w > u
   This creates a deterministic canonical order.
   ================================================================ */

inline bool higher_priority(int u, int w)
{
    size_t du = adj[u].size();
    size_t dw = adj[w].size();

    if (dw > du)
        return true;

    if (dw == du && w > u)
        return true;

    return false;
}

/* ================================================================
   VECTOR HASH
   ================================================================ */

struct VectorHash
{
    size_t operator()(const vector<int>& v) const noexcept
    {
        size_t h = 1469598103934665603ULL;

        for (int x : v) {
            h ^= static_cast<size_t>(
                static_cast<uint32_t>(x)
            );
            h *= 1099511628211ULL;
        }

        return h;
    }
};

/* ================================================================
   BUCKET KEY

   THIS IS THE ORIGINAL BUCKETING IDEA AND IS KEPT UNCHANGED.

       selected left tuple
       +
       canonical sign bucket
   ================================================================ */

struct BucketKey
{
    vector<int> vertices;
    ull bucket;

    bool operator==(const BucketKey& other) const
    {
        return bucket == other.bucket &&
               vertices == other.vertices;
    }
};

struct BucketKeyHash
{
    size_t operator()(const BucketKey& key) const noexcept
    {
        size_t h = VectorHash()(key.vertices);

        h ^= static_cast<size_t>(key.bucket)
             + 0x9e3779b97f4a7c15ULL
             + (h << 6)
             + (h >> 2);

        return h;
    }
};

/* ================================================================
   SIGN PATTERN

   Exactly the same bit construction as the existing generalized
   implementation:

       bit p-1 = sign(anchor,v)
       ...
       bit 0   = sign(last selected left,v)
   ================================================================ */

ull build_sign_pattern(
    int u,
    int v,
    const vector<int>& selected)
{
    int p = static_cast<int>(selected.size()) + 1;

    ull pattern = 0;

    int s = get_edge_sign(u, v);

    pattern |= static_cast<ull>(s) << (p - 1);

    for (int i = 0;
         i < static_cast<int>(selected.size());
         ++i)
    {
        int w = selected[i];

        s = get_edge_sign(w, v);

        pattern |= static_cast<ull>(s)
                   << (p - 2 - i);
    }

    return pattern;
}

/* ================================================================
   COMPLEMENT CANONICALIZATION

   UNCHANGED BUCKETING:

       bucket = min(pattern, complement(pattern))
   ================================================================ */

ull canonical_bucket(ull pattern, int p)
{
    ull mask;

    if (p == 64)
        mask = ~0ULL;
    else
        mask = (1ULL << p) - 1ULL;

    ull complement = pattern ^ mask;

    return min(pattern, complement);
}

/* ================================================================
   BIPARTITE (p,q)-CORE PRUNING

   Necessary conditions:

       left degree  >= q
       right degree >= p

   Remove violating vertices iteratively.

   This pruning is sign-independent and therefore cannot remove a
   valid (p,q)-biclique.
   ================================================================ */

void core_prune(int p, int q)
{
    vector<unsigned char> activeL(nLeft, 1);
    vector<unsigned char> activeR(nRight, 1);

    vector<int> degL(nLeft);
    vector<int> degR(nRight);

    for (int u = 0; u < nLeft; ++u)
        degL[u] = static_cast<int>(adj[u].size());

    for (int v = 0; v < nRight; ++v) {
        int gv = nLeft + v;
        degR[v] = static_cast<int>(adj[gv].size());
    }

    queue<int> qL;
    queue<int> qR;

    for (int u = 0; u < nLeft; ++u) {
        if (degL[u] < q)
            qL.push(u);
    }

    for (int v = 0; v < nRight; ++v) {
        if (degR[v] < p)
            qR.push(v);
    }

    while (!qL.empty() || !qR.empty()) {

        while (!qL.empty()) {

            int u = qL.front();
            qL.pop();

            if (!activeL[u])
                continue;

            if (degL[u] >= q)
                continue;

            activeL[u] = 0;
            ++stats.coreRemovedLeft;

            for (int gv : adj[u]) {

                if (gv < nLeft)
                    continue;

                int rv = gv - nLeft;

                if (!activeR[rv])
                    continue;

                --degR[rv];

                if (degR[rv] < p)
                    qR.push(rv);
            }
        }

        while (!qR.empty()) {

            int rv = qR.front();
            qR.pop();

            if (!activeR[rv])
                continue;

            if (degR[rv] >= p)
                continue;

            activeR[rv] = 0;
            ++stats.coreRemovedRight;

            int gv = nLeft + rv;

            for (int u : adj[gv]) {

                if (u >= nLeft)
                    continue;

                if (!activeL[u])
                    continue;

                --degL[u];

                if (degL[u] < q)
                    qL.push(u);
            }
        }
    }

    /*
       Rebuild only active edges.

       IMPORTANT:
       Original compact vertex IDs are retained. Therefore all
       edge signs remain valid and no remapping is necessary.
    */

    vector<vector<int>> newAdj(nVertices);

    ll newEdges = 0;

    for (int u = 0; u < nLeft; ++u) {

        if (!activeL[u])
            continue;

        for (int gv : adj[u]) {

            if (gv < nLeft)
                continue;

            int rv = gv - nLeft;

            if (!activeR[rv]) {
                ++stats.coreRemovedEdges;
                continue;
            }

            newAdj[u].push_back(gv);
            newAdj[gv].push_back(u);

            ++newEdges;
        }
    }

    for (auto& list : newAdj)
        sort(list.begin(), list.end());

    adj.swap(newAdj);

    nEdges = newEdges;

    cout << "\nAfter (p,q)-core pruning:\n";
    cout << "  Removed left vertices  : "
         << stats.coreRemovedLeft << "\n";
    cout << "  Removed right vertices : "
         << stats.coreRemovedRight << "\n";
    cout << "  Removed edges          : "
         << stats.coreRemovedEdges << "\n";
    cout << "  Remaining edges        : "
         << nEdges << "\n";
}

/* ================================================================
   TWO-HOP SUPPORT GRAPH

   Left vertices u,w are connected when:

       |N(u) intersect N(w)| >= q

   This is a necessary condition for u,w to both belong to the
   left side of a (p,q)-biclique.

   The graph is then oriented using the same canonical ordering.

   This is a strong pruning structure because every pair inside the
   selected p-left set must have q common right neighbors.
   ================================================================ */

struct TwoHopData
{
    vector<vector<int>> undirected;
    vector<vector<int>> forward;

    // forward-degree in oriented 2-hop graph
    vector<int> forwardDegree;

    // total degree in undirected 2-hop graph
    vector<int> totalDegree;

    // canonical rank
    vector<int> rank;
};

TwoHopData build_two_hop(int p, int q)
{
    TwoHopData T;

    T.undirected.assign(nLeft, {});
    T.forward.assign(nLeft, {});
    T.forwardDegree.assign(nLeft, 0);
    T.totalDegree.assign(nLeft, 0);
    T.rank.assign(nLeft, 0);

    /*
       Timestamped common-neighbor counting.

       seen[w] == stamp means w has appeared through at least one
       right neighbor of current u.

       cnt[w] = number of distinct common right neighbors.
    */

    vector<int> seen(nLeft, 0);
    vector<int> cnt(nLeft, 0);

    int stamp = 0;

    for (int u = 0; u < nLeft; ++u) {

        if (static_cast<int>(adj[u].size()) < q)
            continue;

        ++stamp;

        for (int gv : adj[u]) {

            if (gv < nLeft)
                continue;

            /*
               gv is a right vertex.
            */

            for (int w : adj[gv]) {

                if (w == u || w >= nLeft)
                    continue;

                if (seen[w] != stamp) {
                    seen[w] = stamp;
                    cnt[w] = 1;
                }
                else {
                    ++cnt[w];
                }
            }
        }

        for (int w = u + 1; w < nLeft; ++w) {

            if (seen[w] == stamp && cnt[w] >= q) {

                T.undirected[u].push_back(w);
                T.undirected[w].push_back(u);
            }
        }
    }

    /*
       Total degree.
    */

    for (int u = 0; u < nLeft; ++u)
        T.totalDegree[u] =
            static_cast<int>(T.undirected[u].size());

    /*
       Same canonical ordering as the existing implementation:

           higher original bipartite degree first,
           vertex ID breaks ties.
    */

    vector<int> order(nLeft);

    iota(order.begin(), order.end(), 0);

    sort(
        order.begin(),
        order.end(),
        [](int a, int b)
        {
            size_t da = adj[a].size();
            size_t db = adj[b].size();

            if (da != db)
                return da > db;

            return a > b;
        }
    );

    for (int i = 0; i < nLeft; ++i)
        T.rank[order[i]] = i;

    /*
       Orient the 2-hop graph according to rank.
    */

    for (int u = 0; u < nLeft; ++u) {

        for (int w : T.undirected[u]) {

            if (T.rank[u] < T.rank[w])
                T.forward[u].push_back(w);
        }

        sort(
            T.forward[u].begin(),
            T.forward[u].end(),
            [&](int a, int b)
            {
                return T.rank[a] < T.rank[b];
            }
        );

        T.forwardDegree[u] =
            static_cast<int>(T.forward[u].size());
    }

    for (int u = 0; u < nLeft; ++u)
        stats.twoHopEdges += T.forward[u].size();

    cout << "\n2-hop pruning graph:\n";
    cout << "  Directed support edges : "
         << stats.twoHopEdges << "\n";

    return T;
}

/* ================================================================
   SORTED INTERSECTION BY VERTEX ID

   Used for right-side common-neighbor intersections.
   ================================================================ */

vector<int> intersect_sorted(
    const vector<int>& A,
    const vector<int>& B)
{
    vector<int> C;

    C.reserve(min(A.size(), B.size()));

    size_t i = 0;
    size_t j = 0;

    while (i < A.size() && j < B.size()) {

        if (A[i] == B[j]) {
            C.push_back(A[i]);
            ++i;
            ++j;
        }
        else if (A[i] < B[j]) {
            ++i;
        }
        else {
            ++j;
        }
    }

    return C;
}

/* ================================================================
   INTERSECTION OF FORWARD 2-HOP CANDIDATES

   All vectors are sorted by canonical rank.

   Only vertices with rank > minRank are accepted.

   This ensures that the same p-left tuple is generated exactly
   once.
   ================================================================ */

vector<int> intersect_forward(
    const vector<int>& A,
    const vector<int>& B,
    const vector<int>& rank,
    int minRank)
{
    vector<int> C;

    C.reserve(min(A.size(), B.size()));

    size_t i = 0;
    size_t j = 0;

    while (i < A.size() && j < B.size()) {

        int ra = rank[A[i]];
        int rb = rank[B[j]];

        if (ra == rb) {

            if (ra > minRank)
                C.push_back(A[i]);

            ++i;
            ++j;
        }
        else if (ra < rb) {
            ++i;
        }
        else {
            ++j;
        }
    }

    return C;
}

/* ================================================================
   COMMON-RIGHT COUNT FOR A LEFT VERTEX

   Used for cheap candidate pruning.

   Since this is called repeatedly, the caller should normally use
   it only after the candidate has passed other cheap tests.
   ================================================================ */

inline size_t common_right_count(
    const vector<int>& commonRight,
    int u)
{
    size_t i = 0;
    size_t j = 0;
    size_t count = 0;

    const auto& B = adj[u];

    while (i < commonRight.size() && j < B.size()) {

        if (commonRight[i] == B[j]) {
            ++count;
            ++i;
            ++j;
        }
        else if (commonRight[i] < B[j]) {
            ++i;
        }
        else {
            ++j;
        }
    }

    return count;
}

/* ================================================================
   FORWARD SUPPORT OF CANDIDATE

   Candidate u needs at least "needMore" later left vertices.

   We count only vertices in candidates that also belong to u's
   forward 2-hop neighborhood.

   This is stronger than merely checking candidates.size().
   ================================================================ */

bool has_enough_forward_candidates(
    const vector<int>& candidates,
    size_t startPos,
    int u,
    const TwoHopData& T,
    int needMore)
{
    if (needMore <= 0)
        return true;

    const vector<int>& out = T.forward[u];

    size_t i = startPos;
    size_t j = 0;

    int count = 0;

    while (i < candidates.size() && j < out.size()) {

        int a = candidates[i];
        int b = out[j];

        int ra = T.rank[a];
        int rb = T.rank[b];

        if (ra == rb) {
            ++count;
            ++i;
            ++j;

            if (count >= needMore)
                return true;
        }
        else if (ra < rb) {
            ++i;
        }
        else {
            ++j;
        }
    }

    return count >= needMore;
}

/* ================================================================
   BUCKETING FUNCTION

   THIS IS THE KEY POINT:

   The original bucket construction is preserved.

   For every complete p-left tuple:

       for every common right vertex v:
           pattern = build_sign_pattern(...)
           bucket  = canonical_bucket(...)
           ++bucket_count[{left_tuple,bucket}]

   Then:

       answer += C(bucket_frequency,q)
   ================================================================ */

ll bucket_complete_left_tuple(
    int anchor,
    const vector<int>& combination,
    const vector<int>& commonRights,
    int p,
    int q)
{
    vector<int> left_tuple;

    left_tuple.reserve(p);

    left_tuple.push_back(anchor);

    for (int w : combination)
        left_tuple.push_back(w);

    unordered_map<ull, ll> localBucket;

    /*
       Only 2^(p-1) buckets are possible.

       Reserving based on p keeps hashing efficient for small p.
    */

    size_t reserveSize = 64;

    if (p <= 16)
        reserveSize = static_cast<size_t>(1ULL << (p - 1));

    reserveSize =
        min<size_t>(reserveSize, commonRights.size() * 2 + 1);

    localBucket.reserve(reserveSize);

    for (int v : commonRights) {

        ull pattern =
            build_sign_pattern(
                anchor,
                v,
                combination
            );

        ull bucket =
            canonical_bucket(
                pattern,
                p
            );

        ++localBucket[bucket];
    }

    ll contribution = 0;

    for (const auto& x : localBucket) {

        if (x.second >= q) {

            ++stats.bucketEntries;

            contribution +=
                nChooseK(x.second, q);
        }
    }

    return contribution;
}

/* ================================================================
   GENERATE COMBINATIONS WITH PRUNING

   We retain the original bucketing stage.

   The difference is that combinations are no longer blindly
   generated. At every level we check:

       - enough remaining candidates
       - every newly selected vertex keeps >= q common rights
       - enough forward 2-hop support remains

   This is the main search-space pruning.
   ================================================================ */

ll generate_pruned_combinations(
    int anchor,
    const vector<int>& candidates,
    size_t start,
    int need,
    vector<int>& current,
    const vector<int>& commonRights,
    const TwoHopData& T,
    int p,
    int q)
{
    if (need == 0) {

        ++stats.completeLeftTuples;

        return bucket_complete_left_tuple(
            anchor,
            current,
            commonRights,
            p,
            q
        );
    }

    size_t remaining =
        candidates.size() - start;

    if (remaining < static_cast<size_t>(need))
        return 0;

    ll total = 0;

    /*
       We need "need" vertices.
       The last valid starting position is:
           candidates.size() - need
    */

    size_t last =
        candidates.size() - static_cast<size_t>(need);

    for (size_t pos = start; pos <= last; ++pos) {

        int u = candidates[pos];

        /*
           P7: Remaining-candidate pruning.
        */

        size_t after =
            candidates.size() - pos - 1;

        if (after + 1 < static_cast<size_t>(need))
            break;

        /*
           P6: Intersect common right neighbors.

           Any selected left vertex must preserve at least q
           common right vertices.
        */

        vector<int> nextCommon =
            intersect_sorted(
                commonRights,
                adj[u]
            );

        if (nextCommon.size() < static_cast<size_t>(q)) {

            ++stats.combinationsRejectedSupport;
            continue;
        }

        /*
           P5/P9:
           The selected u must have enough forward 2-hop support
           to complete the remaining left tuple.
        */

        int needAfter = need - 1;

        if (needAfter > 0) {

            if (!has_enough_forward_candidates(
                    candidates,
                    pos + 1,
                    u,
                    T,
                    needAfter))
            {
                ++stats.combinationsRejectedSupport;
                continue;
            }
        }

        current.push_back(u);

        /*
           Build the candidate set for the next level.

           This is the intersection of:
               current candidates
               and forward 2-hop neighbors of u
        */

        vector<int> nextCandidates =
            intersect_forward(
                candidates,
                T.forward[u],
                T.rank,
                T.rank[u]
            );

        /*
           P7:
           Need enough vertices for the remaining depth.
        */

        if (nextCandidates.size() >=
            static_cast<size_t>(needAfter))
        {
            total +=
                generate_pruned_combinations(
                    anchor,
                    nextCandidates,
                    0,
                    needAfter,
                    current,
                    nextCommon,
                    T,
                    p,
                    q
                );
        }

        current.pop_back();
    }

    return total;
}

/* ================================================================
   GENERALIZED BALANCED (p,q) COUNTING

   IMPORTANT:
       Bucketing remains exactly the same.

   The major change is that the candidate combinations are created
   only after passing the pruning stages.
   ================================================================ */

ll balanced_biclique_count(
    int p,
    int q,
    const TwoHopData& T)
{
    if (p < 2 || q < 2)
        return 0;

    if (p > 63) {
        cerr << "ERROR: p > 63 is not supported by ull sign buckets.\n";
        return 0;
    }

    ll total = 0;

    /*
       Process only left vertices that can actually be roots.
    */

    for (int u = 0; u < nLeft; ++u) {

        /*
           P3/P4:
           Root needs at least p-1 forward 2-hop neighbors.

           Since the orientation is canonical, this avoids generating
           the same left p-tuple from multiple anchors.
        */

        if (T.forwardDegree[u] < p - 1) {
            ++stats.rootsRejectedForward;
            continue;
        }

        /*
           P1 already guarantees degree >= q, but keep this cheap
           check here for safety.
        */

        if (static_cast<int>(adj[u].size()) < q) {
            ++stats.rootsRejectedDegree;
            continue;
        }

        /*
           Root's right neighbors are the initial common-right set.
        */

        const vector<int>& commonRights =
            adj[u];

        const vector<int>& candidates =
            T.forward[u];

        if (candidates.size() < static_cast<size_t>(p - 1))
            continue;

        vector<int> current;
        current.reserve(p - 1);

        total +=
            generate_pruned_combinations(
                u,
                candidates,
                0,
                p - 1,
                current,
                commonRights,
                T,
                p,
                q
            );

        if ((u + 1) % 100 == 0 ||
            u + 1 == nLeft)
        {
            cerr << "\rProcessed roots: "
                 << (u + 1)
                 << " / "
                 << nLeft
                 << flush;
        }
    }

    cerr << "\n";

    return total;
}

/* ================================================================
   CONFIGURATION
   ================================================================ */

void print_configuration(int p, int q)
{
    cout << "\n";
    cout << "==================================================\n";
    cout << "Generalized Balanced Biclique Counter\n";
    cout << "==================================================\n";

    cout << "p = " << p << "\n";
    cout << "q = " << q << "\n";

    if (p <= 20) {
        cout << "Raw sign patterns       : "
             << (1ULL << p)
             << "\n";

        cout << "Complement sign buckets : "
             << (1ULL << (p - 1))
             << "\n";
    }
    else {
        cout << "Raw/bucket pattern count: "
             << "large (not explicitly allocated)"
             << "\n";
    }

    cout << "\nPruning enabled:\n";
    cout << "  [1] (p,q)-core pruning\n";
    cout << "  [2] 2-hop common-right support pruning\n";
    cout << "  [3] degree-based canonical orientation\n";
    cout << "  [4] root forward-degree pruning\n";
    cout << "  [5] candidate forward-degree pruning\n";
    cout << "  [6] common-right intersection pruning\n";
    cout << "  [7] remaining-candidate pruning\n";
    cout << "  [8] per-right candidate-size pruning\n";
    cout << "  [9] pair-support pruning during DFS\n";
    cout << " [10] canonical duplicate-free enumeration\n";

    cout << "==================================================\n";
}

/* ================================================================
   MAIN
   ================================================================ */

int main(int argc, char* argv[])
{
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    if (argc < 4) {

        cerr << "\nUsage:\n";
        cerr << "    " << argv[0]
             << " dataset.txt p q\n\n";

        cerr << "Examples:\n";
        cerr << "    " << argv[0]
             << " BC_signed.txt 3 3\n";

        cerr << "    " << argv[0]
             << " BC_signed.txt 4 4\n";

        cerr << "    " << argv[0]
             << " BC_signed.txt 5 3\n";

        cerr << "    " << argv[0]
             << " BC_signed.txt 6 2\n";

        return EXIT_FAILURE;
    }

    string filename = argv[1];

    int p = atoi(argv[2]);
    int q = atoi(argv[3]);

    if (p <= 1 || q <= 1) {
        cerr << "ERROR: p and q must both be greater than 1.\n";
        return EXIT_FAILURE;
    }

    if (p > 63) {
        cerr << "ERROR: p > 63 is not supported by the current "
             << "64-bit bucket representation.\n";
        return EXIT_FAILURE;
    }

    /*
       Read original graph.
    */

    read_the_graph(filename);

    print_configuration(p, q);

    /*
       ============================================================
       STAGE 1: CORE PRUNING
       ============================================================
    */

    auto tCore0 =
        chrono::high_resolution_clock::now();

    core_prune(p, q);

    auto tCore1 =
        chrono::high_resolution_clock::now();

    /*
       ============================================================
       STAGE 2: TWO-HOP SUPPORT GRAPH
       ============================================================
    */

    auto tHop0 =
        chrono::high_resolution_clock::now();

    TwoHopData T =
        build_two_hop(p, q);

    auto tHop1 =
        chrono::high_resolution_clock::now();

    /*
       ============================================================
       STAGE 3: BUCKETED COUNTING
       ============================================================
    */

    auto tCount0 =
        chrono::high_resolution_clock::now();

    ll answer =
        balanced_biclique_count(
            p,
            q,
            T
        );

    auto tCount1 =
        chrono::high_resolution_clock::now();

    double coreTime =
        chrono::duration<double>(
            tCore1 - tCore0
        ).count();

    double hopTime =
        chrono::duration<double>(
            tHop1 - tHop0
        ).count();

    double countTime =
        chrono::duration<double>(
            tCount1 - tCount0
        ).count();

    double totalTime =
        coreTime +
        hopTime +
        countTime;

    /*
       ============================================================
       RESULTS
       ============================================================
    */

    cout << "\n";
    cout << "==================================================\n";

    cout << "Balanced ("
         << p
         << ","
         << q
         << ") count : "
         << answer
         << "\n";

    cout << "\nTiming:\n";

    cout << "  Core pruning : "
         << fixed << setprecision(6)
         << coreTime
         << " sec\n";

    cout << "  2-hop graph  : "
         << hopTime
         << " sec\n";

    cout << "  Counting     : "
         << countTime
         << " sec\n";

    cout << "  Total        : "
         << totalTime
         << " sec\n";

    cout << "\nPruning statistics:\n";

    cout << "  Core removed left       : "
         << stats.coreRemovedLeft
         << "\n";

    cout << "  Core removed right      : "
         << stats.coreRemovedRight
         << "\n";

    cout << "  Core removed edges      : "
         << stats.coreRemovedEdges
         << "\n";

    cout << "  2-hop directed edges    : "
         << stats.twoHopEdges
         << "\n";

    cout << "  Roots rejected degree   : "
         << stats.rootsRejectedDegree
         << "\n";

    cout << "  Roots rejected forward  : "
         << stats.rootsRejectedForward
         << "\n";

    cout << "  Candidate/support prunes: "
         << stats.combinationsRejectedSupport
         << "\n";

    cout << "  Complete left tuples    : "
         << stats.completeLeftTuples
         << "\n";

    cout << "  Non-empty bucket entries: "
         << stats.bucketEntries
         << "\n";

    cout << "\nMemory:\n";

    cout << "  Peak RSS : "
         << getMemoryUse() / 1024.0
         << " MB\n";

    cout << "==================================================\n";

    return EXIT_SUCCESS;
}
