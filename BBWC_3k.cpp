#define _CRT_SECURE_NO_WARNINGS
#include <bits/stdc++.h>
#include <sys/resource.h>

using namespace std;

using ll = long long;

/* ---------------- HASH FOR PAIR ---------------- */
struct pair_hash {
    size_t operator()(const pair<int,int> &p) const {
        return ((size_t)p.first << 32) ^ (size_t)p.second;
    }
};

/* ---------------- GLOBAL DATA ---------------- */
char *input_address;

vector<int> vertices_in_left;
vector<int> vertices_in_right;

map<ll,ll> vertices[2];          // original id → compact id
vector<vector<int>> adj;         // adjacency list (compact ids)
map<pair<int,int>, int> edge_sign;

ll n_vertices = 0;
ll n_edges = 0;
ll largest_index_in_partition[2];

/* ---------------- UTILITIES ---------------- */
ll getMemoryUse() {
    struct rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    return usage.ru_maxrss;   // KB
}

ll nChoosek(ll n, int k) {
    if (n < k) return 0;
    if (k > n - k) k = n - k;
    ll res = 1;
    for (int i = 1; i <= k; ++i) {
        res = res * (n - i + 1) / i;
    }
    return res;
}

/* ---------------- GRAPH READING ---------------- */
void read_the_graph(char *fin) {
    input_address = fin;

    set<tuple<int,int,int>> edges;
    ifstream in(fin);
    string line;

    while (getline(in, line)) {
        stringstream ss(line);
        int u, v, s;
        if (!(ss >> u >> v >> s)) continue;
        edges.insert({u, v, s});
    }

    for (auto &e : edges) {
        int u, v, s;
        tie(u, v, s) = e;
        vertices[0][u];
        vertices[1][v];
    }

    largest_index_in_partition[0] = 0;
    for (auto &p : vertices[0]) p.second = largest_index_in_partition[0]++;

    largest_index_in_partition[1] = largest_index_in_partition[0];
    for (auto &p : vertices[1]) p.second = largest_index_in_partition[1]++;

    n_vertices = largest_index_in_partition[1];
    adj.assign(n_vertices, vector<int>());

    for (auto &e : edges) {
        int u, v, s;
        tie(u, v, s) = e;
        u = vertices[0][u];
        v = vertices[1][v];

        adj[u].push_back(v);
        adj[v].push_back(u);

        edge_sign[{u, v}] = s;
        edge_sign[{v, u}] = s;
        n_edges++;
    }

    cout << "Input graph: " << fin << "\n";
    cout << "Vertices: " << n_vertices
         << "  Edges: " << n_edges << "\n";
}

/* ---------------- WEDGE COUNTER ---------------- */
struct WedgeCnt {
    ll sym = 0, asym = 0, sab = 0, asb = 0;
};

/* ---------------- BALANCED (3,k) ---------------- */
ll balanced_bb3_k(int k) {
    ll total = 0;
    int L = largest_index_in_partition[0];

    for (int u = 0; u < L; ++u) {
        unordered_map<pair<int,int>, WedgeCnt, pair_hash> cnt;

        for (int v : adj[u]) {
            for (int i = 0; i < (int)adj[v].size(); ++i) {
                int w1 = adj[v][i];
                if (w1 <= u) continue;

                for (int j = i + 1; j < (int)adj[v].size(); ++j) {
                    int w2 = adj[v][j];
                    if (w2 <= u) continue;

                    auto &c = cnt[{w1, w2}];

                    int code =
                        (edge_sign[{u,v}]  << 2) |
                        (edge_sign[{w1,v}] << 1) |
                        (edge_sign[{w2,v}] << 0);

                    if (code == 0b111 || code == 0b000) c.sym++;
                    else if (code == 0b110 || code == 0b001) c.sab++;
                    else if (code == 0b101 || code == 0b010) c.asb++;
                    else c.asym++;
                }
            }
        }

        for (auto &it : cnt) {
            total += nChoosek(it.second.sym,  k);
            total += nChoosek(it.second.asym, k);
            total += nChoosek(it.second.sab,  k);
            total += nChoosek(it.second.asb,  k);
        }
    }
    return total;
}

/* ---------------- MAIN ---------------- */
int main(int argc, char *argv[]) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    if (argc < 3) {
        cerr << "Usage: ./bb3k dataset.txt k\n";
        return 1;
    }

    read_the_graph(argv[1]);
    int k = atoi(argv[2]);

    auto t1 = chrono::high_resolution_clock::now();
    ll ans = balanced_bb3_k(k);
    auto t2 = chrono::high_resolution_clock::now();

    double sec = chrono::duration<double>(t2 - t1).count();

    cout << "Balanced (3," << k << ") count : " << ans << "\n";
    cout << "Time : " << sec << " sec\n";
    cout << "Memory : "
         << getMemoryUse() / (1024.0 * 1024.0) << " MB\n";

    return 0;
}

