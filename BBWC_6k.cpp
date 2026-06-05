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
    template <class T1, class T2, class T3, class T4, class T5>
    size_t operator()(const tuple<T1, T2, T3, T4, T5>& p) const {
        auto hash1 = hash<T1>{}(get<0>(p));
        auto hash2 = hash<T2>{}(get<1>(p));
        auto hash3 = hash<T3>{}(get<2>(p));
        auto hash4 = hash<T4>{}(get<3>(p));
        auto hash5 = hash<T5>{}(get<4>(p));
        return hash1 ^ (hash2 << 1) ^ (hash3 << 2) ^ (hash4 << 3) ^ (hash5 << 4); // Combine hashes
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


/* ll nChoosek(ll n, ll k) {
    if (k > n) return 0;
    if (k == 0 || k == n) return 1;

    ll result = 1;
    for (int i = 1; i <= k; i++) {
        result = result * (n - i + 1) / i;
    }
    return result;
}*/

ll nChoosek(ll n, ll k) {
    if (k > n) return 0;
    if (k == 0 || k == n) return 1;

    // Directly calculate C(n, 2) for the case k = 2
    if (k == 2) {
        return n * (n - 1) / 2;
    }

    ll result = 1;
    for (int i = 1; i <= k; i++) {
        result = result * (n - i + 1) / i;
    }
    return result;
}


ll balanced_bb3(vector<vector<int>> &graph) {
    ll bb3 = 0;
  

    for (int u = 0; u < vertices_in_left.size(); ++u) {
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> sssss_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> ssssa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> sssas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> sssaa_map;        
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> ssass_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> ssasa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> ssaas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> ssaaa_map; // extra
        
        
        
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> sasss_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> sassa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> sasas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> sasaa_map;        
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> saass_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> saasa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> saaas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> saaaa_map; // correct
        
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> assss_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> asssa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> assas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> assaa_map;        
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> asass_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> asasa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> asaas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> asaaa_map; // correct
        
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aasss_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aassa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aasas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aasaa_map;
        
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aaass_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aaasa_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aaaas_map;
        unordered_map<tuple<int, int, int, int, int>, int, tuple_hash> aaaaa_map;

        unordered_set<tuple<int, int, int, int, int>, tuple_hash> n_w;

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
	                    (graph[w2].size() == graph[u].size() && w2 > u )) {

				            for (int m = k + 2; m < graph[v].size(); ++m) {
					            int w3 = graph[v][m];					                           
		                    	if (graph[w3].size() > graph[u].size() || 
		                    	(graph[w3].size() == graph[u].size() && w3 > u )) {
									
									for (int n = k + 3; n < graph[v].size(); ++n) {
										int w4 = graph[v][n];					                           
										if (graph[w4].size() > graph[u].size() || 
										(graph[w4].size() == graph[u].size() && w4 > u)) {

                            for (int o = k + 4; o < graph[v].size(); ++o) {
                               int w5 = graph[v][o];					                           
                                   if (graph[w5].size() > graph[u].size() || 
                                       (graph[w5].size() == graph[u].size() && w5 > u )) {
                                                    
                                              if(w2 > w1 && w3 > w2 && w4 > w3 && w5 > w4) {
                                                    n_w.insert({w1, w2, w3, w4, w5});
                                                      int wedge1 = 0b111111;
                                                        wedge1 = (edge_sign[{u, v}] << 5) | 
                                                                (edge_sign[{w1, v}] << 4) |
                                                                (edge_sign[{w2, v}] << 3) |
                                                                (edge_sign[{w3, v}] << 2) |
                                                                (edge_sign[{w4, v}] << 1) |
                                                                (edge_sign[{w5, v}] << 0);
                                                        
                                                        if(wedge1 == 0b111111 || wedge1 == 0b000000) { //sssss
                                                            sssss_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b111110 || wedge1 == 0b000001) { // ssssa
                                                            ssssa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b111101 || wedge1 == 0b000010) { // sssas
                                                            sssas_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b111100 || wedge1 == 0b000011) {
                                                            sssaa_map[{w1, w2, w3, w4, w5}]++;
                                                        }                                                                                                                
                                                        else if(wedge1 == 0b111011 || wedge1 == 0b000100) { // sssaa
                                                            ssass_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b111010 || wedge1 == 0b000101) {
                                                            ssasa_map[{w1, w2, w3, w4, w5}]++;
                                                        }                                                                                                                
                                                        else if(wedge1 == 0b111001 || wedge1 == 0b000110) {
                                                            ssaas_map[{w1, w2, w3, w4, w5}]++;
                                                        }                                                                                                                
                                                        else if(wedge1 == 0b111000 || wedge1 == 0b000111) {
                                                            ssaaa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        // correct
                                                        
                                                        
                                                        
                                                        
                                                        else if(wedge1 == 0b110111 || wedge1 == 0b001000) {
                                                            sasss_map[{w1, w2, w3, w4, w5}]++;
                                                        }                                                
                                                        else if(wedge1 == 0b110110 || wedge1 == 0b001001) {
                                                            sassa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b110101 || wedge1 == 0b001010) {
                                                            sasas_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b110100 || wedge1 == 0b001011) {
                                                            sasaa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        
                                                        else if(wedge1 == 0b110011 || wedge1 == 0b001100) {
                                                            saass_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b110010 || wedge1 == 0b001101) {
                                                            saasa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b110001 || wedge1 == 0b001110) {
                                                            saaas_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b110000 || wedge1 == 0b001111) {
                                                            saaaa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        
                                                        // correct
                                                        
                                                        				
                                                        else if(wedge1 == 0b101111 || wedge1 == 0b010000) {
                                                            assss_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b101110 || wedge1 == 0b010001) {
                                                            asssa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b101101 || wedge1 == 0b010010) {
                                                            assas_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b101100 || wedge1 == 0b010011) {
                                                            assaa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        
                                                        
                                                        else if(wedge1 == 0b101011 || wedge1 == 0b010100) {
                                                            asass_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b101010 || wedge1 == 0b010101) {
                                                            asasa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b101001 || wedge1 == 0b010110) {
                                                            asaas_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b101000 || wedge1 == 0b010111) {
                                                            asaaa_map[{w1, w2, w3, w4, w5}]++;
                                                        }                                                                                                                
                                                        // correct
                                                        
                                                        
                                                        else if(wedge1 == 0b100111 || wedge1 == 0b011000) {
                                                            aasss_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b100110 || wedge1 == 0b011001) {
                                                            aassa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b100101 || wedge1 == 0b011010) {
                                                            aasas_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b100100 || wedge1 == 0b011011) {
                                                            aasaa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        
                                                        
                                                        
                                                        
                                                        else if(wedge1 == 0b100011 || wedge1 == 0b011100) {
                                                            aaass_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b100010 || wedge1 == 0b011101) {
                                                            aaasa_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b100001 || wedge1 == 0b011110) {
                                                            aaaas_map[{w1, w2, w3, w4, w5}]++;
                                                        }
                                                        else if(wedge1 == 0b100000 || wedge1 == 0b011111) {
                                                            aaaaa_map[{w1, w2, w3, w4, w5}]++;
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
			}
		}

        // Compute the number of balanced 3-cycles from counted pairs
        for (const auto &p : n_w) {
            int w1 = get<0>(p);
            int w2 = get<1>(p);
            int w3 = get<2>(p);
            int w4 = get<3>(p);
            int w5 = get<4>(p);

			int sssss_count = sssss_map[{w1, w2, w3, w4, w5}];
			int ssssa_count = ssssa_map[{w1, w2, w3, w4, w5}];
			int sssas_count = sssas_map[{w1, w2, w3, w4, w5}];
			int sssaa_count = sssaa_map[{w1, w2, w3, w4, w5}];			
			int ssass_count = ssass_map[{w1, w2, w3, w4, w5}];					
			int ssasa_count = ssasa_map[{w1, w2, w3, w4, w5}];
			int ssaas_count = ssaas_map[{w1, w2, w3, w4, w5}];
			int ssaaa_count = ssaaa_map[{w1, w2, w3, w4, w5}];
			
			
			
			int sasss_count = sasss_map[{w1, w2, w3, w4, w5}];
			int sassa_count = sassa_map[{w1, w2, w3, w4, w5}];
			int sasas_count = sasas_map[{w1, w2, w3, w4, w5}];
			int sasaa_count = sasaa_map[{w1, w2, w3, w4, w5}];			
			int saass_count = saass_map[{w1, w2, w3, w4, w5}];
			int saasa_count = saasa_map[{w1, w2, w3, w4, w5}];
			int saaas_count = saaas_map[{w1, w2, w3, w4, w5}];
			int saaaa_count = saaaa_map[{w1, w2, w3, w4, w5}];
			
			
			
			int assss_count = assss_map[{w1, w2, w3, w4, w5}];
			int asssa_count = asssa_map[{w1, w2, w3, w4, w5}];
			int assas_count = assas_map[{w1, w2, w3, w4, w5}];
			int assaa_count = assaa_map[{w1, w2, w3, w4, w5}];
			int asass_count = asass_map[{w1, w2, w3, w4, w5}];			
			int asasa_count = asasa_map[{w1, w2, w3, w4, w5}];
			int asaas_count = asaas_map[{w1, w2, w3, w4, w5}];
			int asaaa_count = asaaa_map[{w1, w2, w3, w4, w5}];
			
			
			
			int aasss_count = aasss_map[{w1, w2, w3, w4, w5}];																					
			int aassa_count = aassa_map[{w1, w2, w3, w4, w5}];
			int aasas_count = aasas_map[{w1, w2, w3, w4, w5}];
			int aasaa_count = aasaa_map[{w1, w2, w3, w4, w5}];			
			int aaass_count = aaass_map[{w1, w2, w3, w4, w5}];
			int aaasa_count = aaasa_map[{w1, w2, w3, w4, w5}];
			int aaaas_count = aaaas_map[{w1, w2, w3, w4, w5}];
			int aaaaa_count = aaaaa_map[{w1, w2, w3, w4, w5}];

			if(sssss_count > 1) {
				bb3 += nChoosek(sssss_count, 2);
			}
			if(ssssa_count > 1) {
				bb3 += nChoosek(ssssa_count, 2);
			}
			if(sssas_count > 1) {
				bb3 += nChoosek(sssas_count, 2);
			}
			if(sssaa_count > 1) {
				bb3 += nChoosek(sssaa_count, 2);
			}
			
			if(ssass_count > 1) {
				bb3 += nChoosek(ssass_count, 2);
			}									
			if(ssasa_count > 1) {
				bb3 += nChoosek(ssasa_count, 2);
			}
			if(ssaas_count > 1) {
				bb3 += nChoosek(ssaas_count, 2);
			}
			if(ssaaa_count > 1) {
				bb3 += nChoosek(ssaaa_count, 2);
			}
			
			
			
			
			
			if(sasss_count > 1) {
				bb3 += nChoosek(sasss_count, 2);
			}
			if(sassa_count > 1) {
				bb3 += nChoosek(sassa_count, 2);
			}
			if(sasas_count > 1) {
				bb3 += nChoosek(sasas_count, 2);
			}
			if(sasaa_count > 1) {
				bb3 += nChoosek(sasaa_count, 2);
			}						
			if(saass_count > 1) {
				bb3 += nChoosek(saass_count, 2);
			}
			if(saasa_count > 1) {
				bb3 += nChoosek(saasa_count, 2);
			}
			if(saaas_count > 1) {
				bb3 += nChoosek(saaas_count, 2);
			}
			if(saaaa_count > 1) {
				bb3 += nChoosek(saaaa_count, 2);
			}
			
			
			
			
			
			
			
			
			if(assss_count > 1) {
				bb3 += nChoosek(assss_count, 2);
			}
			if(asssa_count > 1) {
				bb3 += nChoosek(asssa_count, 2);
			}
			if(assas_count > 1) {
				bb3 += nChoosek(assas_count, 2);
			}
			if(assaa_count > 1) {
				bb3 += nChoosek(assaa_count, 2);
			}			
			if(asass_count > 1) {
				bb3 += nChoosek(asass_count, 2);
			}									
			if(asasa_count > 1) {
				bb3 += nChoosek(asasa_count, 2);
			}
			if(asaas_count > 1) {
				bb3 += nChoosek(asaas_count, 2);
			}
			if(asaaa_count > 1) {
				bb3 += nChoosek(asaaa_count, 2);
			}
			
			
			
			
			if(aasss_count > 1) {
				bb3 += nChoosek(aasss_count, 2);
			}
			if(aassa_count > 1) {
				bb3 += nChoosek(aassa_count, 2);
			}
			if(aasas_count > 1) {
				bb3 += nChoosek(aasas_count, 2);
			}
			if(aasaa_count > 1) {
				bb3 += nChoosek(aasaa_count, 2);
			}
			
			
			if(aaass_count > 1) {
				bb3 += nChoosek(aaass_count, 2);
			}
			if(aaasa_count > 1) {
				bb3 += nChoosek(aaasa_count, 2);
			}
			if(aaaas_count > 1) {
				bb3 += nChoosek(aaaas_count, 2);
			}
			if(aaaaa_count > 1) {
				bb3 += nChoosek(aaaaa_count, 2);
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


