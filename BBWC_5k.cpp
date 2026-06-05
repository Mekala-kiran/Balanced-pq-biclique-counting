#define _CRT_SECURE_NO_WARNINGS
#include <iostream>
#include <string>
#include <cstdlib>
#include <algorithm>
#include <cstring>
#include <time.h>
#include <cstdio>
#include <cassert>
#include <cstdio>
#include <stdio.h>
#include <numeric>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <map>
#include <sstream>
#include <chrono>
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>
#include <boost/random/random_device.hpp>
#include <boost/variant.hpp>
#include<sys/resource.h>

using namespace std;
using namespace boost::random;

#define SZ(x) ((int)x.size())
#define ll long long
#define ull unsigned long long
#define ld long double
#define eps 1e-11
#define max(x,y) ((x)>(y)?(x):(y))
#define min(x,y) ((x)<(y)?(x):(y))

const int ITER_VER = 2200;
const ll shift = 1000 * 1000 * 1000LL;
const double TIME_LIMIT = 20;
const int N_WEDGE_ITERATIONS = 2 * 1000 * 1000 * 10;
const int ITERATIONS_SAMPLING = 5;
const int N_SPARSIFICATION_ITERATIONS = 5;
const int TIME_LIMIT_SPARSIFICATION = 10000; // !half an hour
const int N_FAST_EDGE_BFC_ITERATIONS = 2100; // used for fast edge sampling
const int N_FAST_WEDGE_ITERATIONS = 50; // used for fast wedge sampling

char output_address [2000] ;
char *input_address;



//struct pair_hash {
//    template <class T1, class T2>
//    size_t operator() (const pair<T1, T2> &p) const {
//        auto hash1 = hash<T1>{}(p.first);
//        auto hash2 = hash<T2>{}(p.second);
//        return hash1 ^ hash2;
//    }
//};

struct tuple_hash {
    template <class T1, class T2, class T3, class T4>
    size_t operator()(const tuple<T1, T2, T3, T4>& p) const {
        auto hash1 = hash<T1>{}(get<0>(p));
        auto hash2 = hash<T2>{}(get<1>(p));
        auto hash3 = hash<T3>{}(get<2>(p));
        auto hash4 = hash<T4>{}(get<3>(p));
        return hash1 ^ (hash2 << 1) ^ (hash3 << 2) ^ (hash4 << 3); // Combine hashes
    }
};


set <vector<int>> edges;
map<pair<int,int>,int> edge_sign; 
vector < pair <int, int>> list_of_edges;
map < int, int > vertices [2];
vector <int> index_map;
vector <int> vertices_in_left;
vector <int> vertices_in_right;
vector < vector <int> > adj;
vector < vector < int > > sampled_adj_list;
vector <bool> visited;
vector <int> list_of_vertices;
vector <int> vertex_counter;


ll count_wedge;
ll n_vertices;
ll n_edges;
ld exact_n_bf;
ld exact_n_bf_signed;
ld exact_n_bf_unsigned;
ll n_wedge_in_partition[2];
ll largest_index_in_partition[2];

vector <int> clr;
vector <int> hashmap_C;
vector <ll> sum_wedges;
vector <ll> sum_deg_neighbors;
vector <int> aux_array_two_neighboorhood;



void clear_everything() {
	largest_index_in_partition[0] = largest_index_in_partition[1] = 0;
	n_vertices = 0;
	n_edges = 0;
	edges.clear();
	vertices[0].clear(); vertices[1].clear();
	index_map.clear();
	vertices_in_left.clear();
	vertices_in_right.clear();
	adj.clear();
	sampled_adj_list.clear();
	visited.clear();
	//list_of_edges.clear();
	vertex_counter.clear();
	clr.clear();
	hashmap_C.clear();
	sum_wedges.clear();
	sum_deg_neighbors.clear();
	aux_array_two_neighboorhood.clear();
}

void resize_all() {
	clr.resize(n_vertices);
	hashmap_C.resize(n_vertices);
	aux_array_two_neighboorhood.resize(n_vertices);
	sum_wedges.resize(n_vertices);
	visited.resize(n_vertices);
	index_map.resize(n_vertices);
	sum_deg_neighbors.resize(n_vertices);
}



void add_vertex(int A, int side) {
	if (vertices[side].find(A) == vertices[side].end()) {
		if (side == 0) vertices_in_left.push_back(A);
		else vertices_in_right.push_back(A);
		vertices[side][A] = 1;
	}
}

void add_edge(int &A, int &B, int &sign) {
	add_vertex(A, 0);
	add_vertex(B, 1);

	if (edges.find({A,B,sign}) == edges.end()) {
		edges.insert({A,B,sign});

		n_edges++;
	}
}

void get_index(int &A, int side) {
	if (vertices[side].find(A) == vertices[side].end()) {
		vertices[side][A] = largest_index_in_partition[side] ++ ;
		/*print A and vertices[side][A] to get the generated id for the vertex A*/
		
		
		//cout<<"i am A"<<'\t'<<A<<'\n';
		// cout<< A << " " << side << " " << vertices[side][A]<<'\n';		
	}
	A = vertices[side][A];
}

bool all_num(string &s) {
	for (int i = 0; i < SZ(s); i++) if ((s[i] >= '0' && s [i] <= '9') == false) return false;
	return true;
}

void get_graph() {
	freopen(input_address, "r", stdin); //tries to open a file with a file stream that is associated with another opened file.
	printf("[%d:] File Opened\n", __LINE__);
	string s;
	cin.clear(); //clears the error flag on cin 
	while (getline(cin, s)) { //to read a string or a line from an input stream
 		stringstream ss; ss << s; //A stringstream associates a string object with a stream allowing you to read from the string as if it were a stream (like cin). To use stringstream, we need to include sstream header file.
 		
		vector <string> vec_str; 
		for (string z; ss >> z; vec_str.push_back(z));//push elements into a vector from the back
		if (SZ(vec_str) >= 2) {
			bool is_all_num = true;
			for (int i = 0; i < min (2, SZ(vec_str)) ; i++) is_all_num &= all_num(vec_str[i]);
			if (is_all_num) {
				int A, B, sign;
				ss.clear(); ss << vec_str[0]; ss >> A;
				ss.clear(); ss << vec_str[1]; ss >> B;
                ss.clear(); ss << vec_str[2]; ss >> sign;
				add_edge(A, B, sign);
				
			}
		}
	}
	printf("[%d:] File Reading Done!\n", __LINE__);
	vertices[0].clear();
	vertices[1].clear();
	largest_index_in_partition[0] = 0;
	largest_index_in_partition[1] = SZ(vertices_in_left);
	n_vertices = SZ(vertices_in_left) + SZ(vertices_in_right);
	adj.resize(n_vertices, vector <int> ());
	for (auto edge : edges) {
		int A = edge[0];  
		int B = edge[1];
        int sign = edge[2];
		get_index(A, 0);
		get_index(B, 1);
		adj[A].push_back(B);
		adj[B].push_back(A);
        //list_of_edges.push_back(make_pair(A, B)); 
        edge_sign[{A, B}] = sign;
		edge_sign[{B, A}] = sign;
		
		
	}
	resize_all();

	n_wedge_in_partition[0] = 0;
	for (int i = 0; i < largest_index_in_partition[0]; i++) {
		n_wedge_in_partition[0] += (((ll)SZ(adj[i])) * (SZ(adj[i]) - 1)) >> 1;
	}
	n_wedge_in_partition[1] = 0;
	for (int i = largest_index_in_partition[0]; i < largest_index_in_partition[1]; i++) {
		n_wedge_in_partition[1] += ((ll)SZ(adj[i]) * (SZ(adj[i]) - 1)) >> 1;
	}
	for (int i = 0; i < n_vertices; i++) {
		sort(adj[i].begin(), adj[i].end());
		sum_deg_neighbors[i] = 0;
		for (auto neighbor : adj[i]) {
			sum_deg_neighbors[i] += SZ(adj[neighbor]);
		}
	}
	//cerr << " for test # edges :: " << SZ(list_of_edges) << " left :: " << SZ(vertices_in_left) << " right :: "  << SZ(vertices_in_right) << endl;
	//sort(list_of_edges.begin(), list_of_edges.end());
	edges.clear();
	fclose(stdin);
}

/*This function returns 1 if priority(u) < priority(v), otherwise it returns 0*/
//int priority(int u, int v){
//}

void read_the_graph(char *fin) {
	clear_everything();
	//cerr << " Insert the input (bipartite network) file location" << endl;
	//cerr << " >>> "; 
	input_address = fin;
	//cerr << " Insert the output file" << endl;
	//cerr << " >>> "; cin >> output_address;
	//freopen(output_address, "w", stdout);
	cerr << " ---------------------------------------------------------------------------------------------------------------------- \n";
	cerr << "| * Note that edges should be separated line by line.\n\
| In each line, the first integer number is considered as a vertex in the left partition of bipartite network, \n\
| and the second integer number is a vertex in the right partition. \n\
| In addition, multiple edges are removed from the given bipartite network.\n\
| Also, note that in this version of the source code, we did NOT remove vertices with degree zero.\n";
	cerr << " ---------------------------------------------------------------------------------------------------------------------- \n";

	cerr << " Processing the graph ... (please wait) \n";

	get_graph();   //function() from 27th line

	cout << " -------------------------------------------------------------------------- \n";
	cout << "Input graph: " << input_address << "\n";
	cout << " The graph is processed - there are " << n_vertices << " vertices and " << n_edges << " edges  \n";
	cout << " -------------------------------------------------------------------------- \n";
}


ll nChoosek(ll n, ll k) {
    if (k > n) return 0;
    if (k == 0 || k == n) return 1;

    ll result = 1;
    for (int i = 1; i <= k; i++) {
        result = result * (n - i + 1) / i;
    }
    return result;
}

ll balanced_bb3(vector<vector<int>> &graph) {
    ll bb3 = 0;
  

    for (int u = 0; u < vertices_in_left.size(); ++u) {
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> ssss_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> sssa_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> ssas_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> sass_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> ssaa_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> sasa_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> saas_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> saaa_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> asss_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> assa_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> asas_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> asaa_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> aass_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> aasa_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> aaas_map;
        unordered_map<tuple<int, int, int, int>, int, tuple_hash> aaaa_map;

        unordered_set<tuple<int, int, int, int>, tuple_hash> n_w;

        for (int j = 0; j < graph[u].size(); ++j) {
            int v = graph[u][j];
            int sign_sum = edge_sign[{u, v}];

            for (int k = 0; k < graph[v].size(); ++k) {
                int w1 = graph[v][k];
				if (graph[w1].size() > graph[u].size() || 
				(graph[w1].size() == graph[u].size() && w1 > u)){  

                    for (int l = k + 1; l < graph[v].size(); ++l) {
                        int w2 = graph[v][l];
                        if (graph[w2].size() > graph[u].size() || 
	                    (graph[w2].size() == graph[u].size() && w2 > u)) {

				            for (int m = k + 2; m < graph[v].size(); ++m) {
					            int w3 = graph[v][m];					                           
		                    	if (graph[w3].size() > graph[u].size() || 
		                    	(graph[w3].size() == graph[u].size() && w3 > u)) {
									
									for (int n = k + 3; n < graph[v].size(); ++n) {
										int w4 = graph[v][n];					                           
										if (graph[w4].size() > graph[u].size() || 
										(graph[w4].size() == graph[u].size() && w4 > u)) {
					                
											if(w2 > w1 && w3 > w2 && w4 > w3) {
												n_w.insert({w1, w2, w3, w4});
												int wedge1 = 0b11111;
												wedge1 = (edge_sign[{u, v}] << 4) | 
														 (edge_sign[{w1, v}] << 3) |
														 (edge_sign[{w2, v}] << 2) |
														 (edge_sign[{w3, v}] << 1) |
														 (edge_sign[{w4, v}] << 0);
												
												if(wedge1 == 0b11111 || wedge1 == 0b00000) {
													ssss_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b11110 || wedge1 == 0b00001) {
													sssa_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b11101 || wedge1 == 0b00010) {
													ssas_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b11100 || wedge1 == 0b00011) {
													ssaa_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b11011 || wedge1 == 0b00100) {
													sass_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b11010 || wedge1 == 0b00101) {
													sasa_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b11001 || wedge1 == 0b00110) {
													saas_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b11000 || wedge1 == 0b00111) {
													saaa_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10111 || wedge1 == 0b01000) {
													asss_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10110 || wedge1 == 0b01001) {
													assa_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10101 || wedge1 == 0b01010) {
													asas_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10100 || wedge1 == 0b01011) {
													asaa_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10011 || wedge1 == 0b01100) {
													aass_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10010 || wedge1 == 0b01101) {
													aasa_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10001 || wedge1 == 0b01110) {
													aaas_map[{w1, w2, w3, w4}]++;
												}
												else if(wedge1 == 0b10000 || wedge1 == 0b01111) {
													aaaa_map[{w1, w2, w3, w4}]++;
												}				
											}
										}
									}
								}
							}
						}
					}
				}
			}
		}

        // Compute the number of balanced 3-cycles from counted pairs
        for (const auto &p : n_w) {
            int w1 = get<0>(p);
            int w2 = get<1>(p);
            int w3 = get<2>(p);
            int w4 = get<3>(p);

			int ssss_count = ssss_map[{w1, w2, w3, w4}];
			int sssa_count = sssa_map[{w1, w2, w3, w4}];
			int ssas_count = ssas_map[{w1, w2, w3, w4}];
			int sass_count = sass_map[{w1, w2, w3, w4}];
			int ssaa_count = ssaa_map[{w1, w2, w3, w4}];
			int sasa_count = sasa_map[{w1, w2, w3, w4}];
			int saas_count = saas_map[{w1, w2, w3, w4}];
			int saaa_count = saaa_map[{w1, w2, w3, w4}];
			int asss_count = asss_map[{w1, w2, w3, w4}];
			int assa_count = assa_map[{w1, w2, w3, w4}];
			int asas_count = asas_map[{w1, w2, w3, w4}];
			int asaa_count = asaa_map[{w1, w2, w3, w4}];
			int aass_count = aass_map[{w1, w2, w3, w4}];
			int aasa_count = aasa_map[{w1, w2, w3, w4}];
			int aaas_count = aaas_map[{w1, w2, w3, w4}];
			int aaaa_count = aaaa_map[{w1, w2, w3, w4}];

			if(ssss_count > 1) {
				bb3 += nChoosek(ssss_count, 3);
			}
			if(sssa_count > 1) {
				bb3 += nChoosek(sssa_count, 3);
			}
			if(ssas_count > 1) {
				bb3 += nChoosek(ssas_count, 3);
			}
			if(sass_count > 1) {
				bb3 += nChoosek(sass_count, 3);
			}
			if(ssaa_count > 1) {
				bb3 += nChoosek(ssaa_count, 3);
			}
			if(sasa_count > 1) {
				bb3 += nChoosek(sasa_count, 3);
			}
			if(saas_count > 1) {
				bb3 += nChoosek(saas_count, 3);
			}
			if(saaa_count > 1) {
				bb3 += nChoosek(saaa_count, 3);
			}
			if(asss_count > 1) {
				bb3 += nChoosek(asss_count, 3);
			}
			if(assa_count > 1) {
				bb3 += nChoosek(assa_count, 3);
			}
			if(asas_count > 1) {
				bb3 += nChoosek(asas_count, 3);
			}
			if(asaa_count > 1) {
				bb3 += nChoosek(asaa_count, 3);
			}
			if(aass_count > 1) {
				bb3 += nChoosek(aass_count, 3);
			}
			if(aasa_count > 1) {
				bb3 += nChoosek(aasa_count, 3);
			}
			if(aaas_count > 1) {
				bb3 += nChoosek(aaas_count, 3);
			}
			if(aaaa_count > 1) {
				bb3 += nChoosek(aaaa_count, 3);
			}
        }
    }

    return bb3;
}

 // end implement code  		


void exact_algorithm_time_tracker(){

	std::chrono::_V2::system_clock::time_point t_start, t_end;
	t_start = std::chrono::high_resolution_clock::now();	
    	ll total_balanced_bb3 = balanced_bb3(adj); 
	t_end = std::chrono::high_resolution_clock::now();	
	double elapsed_time_all_balanced_bb3 = std::chrono::duration<double, std::milli>(t_end - t_start).count();
	
	    printf("Total number of all_balanced_bb3: %lld \t time taken: %f sec.\n", total_balanced_bb3, elapsed_time_all_balanced_bb3 / 1000);

	
	
}
ll getMemoryUse(){
    int who = RUSAGE_SELF;
    struct rusage usage;
    getrusage(who, &usage);
    return usage.ru_maxrss;
}

int main(int argc, char *argv[])
{
	std::ios::sync_with_stdio(false);
	read_the_graph(argv[1]);
	exact_algorithm_time_tracker();
	cout << "Memory usage : " << getMemoryUse() / (1024.0*1024.0) << "MB" << endl;
}


