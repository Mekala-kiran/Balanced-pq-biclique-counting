//
//  bclist_new.h
//  
//
//  Created by 杨建业 on 2021/3/25.
//

#ifndef bclist_new_h
#define bclist_new_h

#include <iostream>
#include<fstream>
#include <cstdio>
#include <string>
#include <cstring>
#include <sstream>
#include <vector>
#include <set>
#include <map>
#include <unordered_set>
#include <unordered_map>
#include <queue>
#include <algorithm>
#include <time.h>
#include <cmath>
#include <random>
#include <sys/resource.h>

//#define COUNT_ONLY

//#define LARGE_BICLIQUES

//#define IS_DEBUGGING

//#define TRIM_BY_TWO_HOP_NEIGHBORS

#define USE_CORE_REDUCTION

//#define USE_TOW_HOP_REDUCTION

#define SZ(x) ((int)x.size())
#define max(x,y) ((x)>(y)?(x):(y))
#define min(x,y) ((x)<(y)?(x):(y))

#define NTWOHOPS 10000

#define SAMPLE_RATE 0.01

#define MAX_N 10000000
#define MAX_K 20


using namespace std;

typedef unsigned long long lint;

double time_counter0 = 0.0;
double time_counter1 = 0.0;
lint total_count = 0;

lint combination_cache[MAX_N+1][MAX_K+1] = {0};
lint my_factorial_cache[MAX_N+1][MAX_K+1] = {0};

class VertexDegree{
public:
    unsigned vertex;
    unsigned degree;
    inline bool operator < (const VertexDegree &other) const {
        return degree > other.degree || (degree == other.degree && vertex < other.vertex);
    }
    
    VertexDegree();
    VertexDegree(unsigned v, unsigned d);
    ~VertexDegree();
};
bool cmpByDegAsc(VertexDegree &v1, VertexDegree &v2){
    return v1.degree < v2.degree || (v1.degree == v2.degree && v1.vertex < v2.vertex);
}

class LargeBiclique{
public:
    vector<unsigned> left_vertices;
    vector<unsigned> right_vertices;
    unsigned size;
    
    inline bool operator < (const LargeBiclique &other) const {
        return size > other.size;
    }
    
    LargeBiclique();
    LargeBiclique(vector<unsigned> &l_vertices, vector<unsigned> &r_vertices);
    ~LargeBiclique();
};

class Tools{
public:
    static vector<unsigned> intersection(vector<unsigned> &vec1, vector<unsigned> &vec2);
    static vector<unsigned> intersection(vector<unsigned> &vec1, vector<unsigned> &vec2, int offset1, int offset2);
    static vector<unsigned> merge(vector<unsigned> &vec1, vector<unsigned> &vec2);
    static unsigned intersection_count(vector<unsigned> &vec1, vector<unsigned> &vec2);
    static lint choose(lint n, lint k);
    static lint my_factorial(lint n, lint k);
    static string toString(vector<unsigned> &vec);
    static vector<unsigned> toVector(const string &str);
};

class SpecialBigraph {
public:
    unsigned num_edges;
    unsigned num_vertices;
    
    unsigned n_vertices[2];
    map<unsigned, unsigned> vertices[2];
    #ifdef LARGE_BICLIQUES
    unordered_map<unsigned, unsigned> original_ids;
    #endif
    
    vector<unsigned> vertices_in_left;
    vector<unsigned> vertices_in_right;
    
    vector<unsigned> all_vertices;
    
    //unordered_map<int, int> vertexranks;
    unordered_map<unsigned, unsigned> vertexids;
    
    unsigned *deg;
    vector< vector <unsigned> > adj_vec;
    //vector< vector <unsigned> > two_hop_adj_vec;
    unsigned **two_hop_adj_vec;
    unsigned *two_hop_adj_size;
    unsigned *two_hop_adj_maxsize;
    //set< pair <unsigned, unsigned> > edges;
    set <vector<unsigned>> edges;
    map<pair<unsigned,unsigned>,unsigned> edge_sign;
    vector< pair <unsigned, unsigned> > list_of_edges;
    
    vector<unsigned> clique_vertices_in_left;
    
    vector< pair<vector<unsigned>, vector<unsigned> > > bcliques;
    
    unordered_map<string, vector<unsigned> > large_bcliques_map;
    
    vector<LargeBiclique> large_bcliques;
    
    vector<LargeBiclique> max_edge_cover_bcliques;
    
    string get_complement(const string& bit_string);
    
    lint largest_index_in_partition[2];
    
    unsigned p;
    unsigned q;
    unsigned n;
    unsigned priority;
    unsigned use_cost_model;
    
    unsigned *ns;
    unsigned *d;
    unsigned *cd;
    unsigned *adj;
    unsigned **two_hop_d;
    unsigned *two_hop_cd;
    unsigned *two_hop_adj;
    unsigned *lab;
    unsigned **sub;
    unsigned **op_vertices;
    unsigned *op_size;
    lint result_count;
    
private:
    string data_file_path;
    
    bool anchor_left;
    
    void clear_everything();
    bool all_num(string &s);
    void add_vertex(unsigned A, unsigned side);
    void add_edge(unsigned &A, unsigned &B, unsigned &sign);
    void get_index(unsigned &A, unsigned side);
    
    void find_combinations(vector< vector<unsigned> > &combs, lint &comb_count, vector<unsigned> &seed_vertices, vector<unsigned> &comb, unsigned beg_offset, unsigned curr_depth, unsigned total_depth);
    void reformat_graph();
    
    void collect_two_hop_adj();
    void collect_two_hop_adj_bk();
    
    void trim_graph_by_core();
    
    void trim_graph_by_core_bk();
    
    void trim_graph_by_two_hop();
    
    void trim_graph_by_two_hop_bk();
    
    //lint cost_model();
    
    double estimate_cost(unsigned side);
    
    void sort_vertices(unsigned strategy);
    void sort_vertices_bk(unsigned strategy);
    
    void pqclique(unsigned l);
    
    int is_symmetric(int, int, int);

public:
    // tools
    void print(vector<unsigned> vec);
    void print_adj();
    void print_adj(unsigned i);
    void print_two_hop_adj();
    void print_edges();
    void print_deg();
    void print_bclique(ostream &os, vector<unsigned> &left_vertices, vector<unsigned> &right_vertices);
    void print_map(unordered_map<unsigned, unsigned> ids);
    void print_results();
    string make_outfile_name(string dataname, unsigned pv, unsigned qv, unsigned clique_num, unsigned edge_num);
    
    SpecialBigraph(string in_path, unsigned p_value, unsigned q_value, unsigned priority_strategy, unsigned use_cost_model_flag=1);
    ~SpecialBigraph();
    void read_graph();
    
    bool prepare_graph();
    
    void count_butterflies();
    
    void listing_cliques();
    
    void retrieve_edge_cover_result();
    
    long getMemoryUse();
};


/*class SetHandler{
public:
    vector<LargeBiclique>
};*/


#endif /* bclist_new_h */
