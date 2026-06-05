#include <bits/stdc++.h>
#include <sys/resource.h>
using namespace std;

using ll  = long long;
using ull = unsigned long long;

struct Edge { int to; int sign; };

vector<vector<Edge>> adj;      // left → right
int part_end[2];
int P,Q;

/* ============================================================ */
inline ll Cq(ll n, int q){
    if(n<q) return 0;
    ll r=1;
    for(int i=1;i<=q;i++) r=r*(n-i+1)/i;
    return r;
}

/* ============================================================ */
void read_graph(const char *file){

    ifstream in(file);
    if(!in){ cerr<<"Cannot open file\n"; exit(1); }

    unordered_map<ll,int> idL,idR;
    vector<tuple<ll,ll,int>> edges;
    ll u,v; int s;

    while(in>>u>>v>>s){
        edges.emplace_back(u,v,s);
        idL.emplace(u,0);
        idR.emplace(v,0);
    }

    int id=0;
    for(auto &p:idL) p.second=id++;
    part_end[0]=id;
    for(auto &p:idR) p.second=id++;

    adj.assign(part_end[0],{});

    for(auto &e:edges){
        tie(u,v,s)=e;
        adj[idL[u]].push_back({idR[v],s});
    }

    for(auto &a:adj)
        sort(a.begin(),a.end(),[](auto&a,auto&b){return a.to<b.to;});
}

/* ============================================================
   WEDGE SUPPORT CHECK
   ============================================================ */
bool strong_pair(int u, int v){
    int cnt=0,a=0,b=0;
    auto &Nu=adj[u];
    auto &Nv=adj[v];
    while(a<Nu.size() && b<Nv.size()){
        if(Nu[a].to==Nv[b].to){ cnt++; a++; b++; }
        else if(Nu[a].to<Nv[b].to) a++;
        else b++;
        if(cnt>=Q) return true;
    }
    return false;
}

/* ============================================================
   LEFT CORE PRUNING
   ============================================================ */
void left_core_prune(){

    int nL=part_end[0];
    bool changed=true;

    while(changed){
        changed=false;

        for(int u=0;u<nL;u++){
            if(adj[u].empty()) continue;

            int cnt=0;
            for(int v=0;v<nL;v++){
                if(u==v || adj[v].empty()) continue;
                if(strong_pair(u,v)){
                    cnt++;
                    if(cnt>=P-1) break;
                }
            }

            if(cnt<P-1){
                adj[u].clear();
                changed=true;
            }
        }
    }
}

/* ============================================================ */
inline void intersect_tp(const vector<int>& S,
                         const vector<Edge>& Nu,
                         const vector<ull>& masks,
                         vector<int>& S2,
                         vector<ull>& masks2,
                         int pos){

    S2.clear();
    masks2.clear();

    int a=0,b=0;
    while(a<S.size() && b<Nu.size()){
        if(S[a]==Nu[b].to){
            S2.push_back(S[a]);
            ull m=masks[a];
            if(Nu[b].sign>0) m|=(1ULL<<pos);
            masks2.push_back(m);
            a++; b++;
        }
        else if(S[a]<Nu[b].to) a++;
        else b++;
    }
}

/* ============================================================ */
inline ll count_masks(const vector<ull>& masks){
    ll freq[32]={0};
    for(ull m:masks){
        ull comp=m^((1ULL<<P)-1);
        freq[min(m,comp)]++;
    }
    ll total=0;
    for(int i=0;i<32;i++) total+=Cq(freq[i],Q);
    return total;
}

/* ============================================================ */
vector<int> Sbuf[6];
vector<ull> Mbuf[6];

/* ============================================================ */
void dfs_enum(vector<int>& L,
              const vector<int>& Cand,
              int start,
              vector<int>& S,
              vector<ull>& masks,
              ll& total){

    int depth=L.size();
    if(depth==P){
        total+=count_masks(masks);
        return;
    }

    int need=P-depth-1;
    vector<int>& S2=Sbuf[depth];
    vector<ull>& masks2=Mbuf[depth];

    for(int i=start;i<Cand.size();i++){
        int u=Cand[i];

        intersect_tp(S,adj[u],masks,S2,masks2,depth);

        if(S2.size()<Q) continue;
        if(Cand.size()-i-1<need) break;

        L.push_back(u);
        dfs_enum(L,Cand,i+1,S2,masks2,total);
        L.pop_back();
    }
}

/* ============================================================ */
ll balanced_biclique_count(){

    ll total=0;

    for(int u=0;u<part_end[0];u++){

        if(adj[u].size()<Q) continue;

        vector<int> S;
        vector<ull> masks;

        for(auto&e:adj[u]){
            S.push_back(e.to);
            masks.push_back(e.sign>0?1ULL:0ULL);
        }

        vector<pair<int,int>> tmp; // (support,v)

        for(int v=u+1;v<part_end[0];v++){
            if(adj[v].size()<Q) continue;

            int cnt=0,a=0,b=0;
            auto &Nu=adj[u];
            auto &Nv=adj[v];

            while(a<Nu.size() && b<Nv.size()){
                if(Nu[a].to==Nv[b].to){ cnt++; a++; b++; }
                else if(Nu[a].to<Nv[b].to) a++;
                else b++;
                if(cnt>=Q) break;
            }

            if(cnt>=Q) tmp.push_back({-cnt,v});
        }

        if(tmp.size()<P-1) continue;

        sort(tmp.begin(),tmp.end());

        vector<int> Cand;
        for(auto&p:tmp) Cand.push_back(p.second);

        vector<int> L={u};
        dfs_enum(L,Cand,0,S,masks,total);
    }

    return total;
}

/* ============================================================ */
int main(int argc,char*argv[]){

    if(argc<4){
        cerr<<"Usage: ./bbpq graph.txt p q\n";
        return 1;
    }

    P=atoi(argv[2]);
    Q=atoi(argv[3]);

    read_graph(argv[1]);
    left_core_prune();  // algorithmic pruning

    auto t1=chrono::high_resolution_clock::now();
    ll ans=balanced_biclique_count();
    auto t2=chrono::high_resolution_clock::now();

    cout<<"Balanced ("<<P<<","<<Q<<") bicliques : "<<ans<<"\n";
    cout<<"Time : "<<chrono::duration<double>(t2-t1).count()<<" sec\n";
}
