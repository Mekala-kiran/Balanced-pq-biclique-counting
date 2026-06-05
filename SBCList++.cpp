//
//  bclist_new.cpp
//  
//
//  Created by 杨建业 on 2021/1/11.
//


#include "bclist_new.h"

VertexDegree::VertexDegree(): vertex(-1), degree(-1){}

VertexDegree::VertexDegree(unsigned v, unsigned d): vertex(v), degree(d){}

VertexDegree::~VertexDegree(){}

LargeBiclique::LargeBiclique(): size(0){}
    
LargeBiclique::LargeBiclique(vector<unsigned> &l_vertices, vector<unsigned> &r_vertices){
    left_vertices = l_vertices;
    right_vertices = r_vertices;
    size = l_vertices.size() * r_vertices.size();
}
    
LargeBiclique::~LargeBiclique(){}

vector<unsigned> Tools::intersection(vector<unsigned> &vec1, vector<unsigned> &vec2){
    return intersection(vec1, vec2, 0, 0);
}

vector<unsigned> Tools::intersection(vector<unsigned> &vec1, vector<unsigned> &vec2, int offset1, int offset2){
    vector<unsigned> ans;
    if(vec1.empty() || vec2.empty() || offset1 >= vec1.size() || offset2 >= vec2.size()){
        return ans;
    }
    
    // we assume vec1 and vec2 are sorted by ascending order of the elements
    unsigned i, j;
    i = offset1;
    j = offset2;
    while(i < vec1.size() && j < vec2.size()){
        if(vec1[i] == vec2[j]){
            ans.emplace_back(vec1[i]);
            i++;
            j++;
        }
        else if(vec1[i] < vec2[j]){
            i++;
        }
        else{
            j++;
        }
    }
    return ans;
}

vector<unsigned> Tools::merge(vector<unsigned> &vec1, vector<unsigned> &vec2){
    vector<unsigned> ans;
    
    // we assume vec1 and vec2 are sorted by ascending order of the elements
    unsigned i, j;
    i = 0;
    j = 0;
    while(i < vec1.size() && j < vec2.size()){
        if(vec1[i] == vec2[j]){
            ans.emplace_back(vec1[i]);
            i++;
            j++;
        }
        else if(vec1[i] < vec2[j]){
            ans.emplace_back(vec1[i]);
            i++;
        }
        else{
            ans.emplace_back(vec2[j]);
            j++;
        }
    }
    return ans;
}

unsigned Tools::intersection_count(vector<unsigned> &vec1, vector<unsigned> &vec2){
    unsigned ans = 0;
    if(vec1.empty() || vec2.empty()){
        return 0;
    }
    
    // we assume vec1 and vec2 are sorted by ascending order of the elements
    unsigned i, j;
    i = j = 0;
    while(i < vec1.size() && j < vec2.size()){
        if(vec1[i] == vec2[j]){
            ans++;
            i++;
            j++;
        }
        else if(vec1[i] > vec2[j]){
            j++;
        }
        else{
            i++;
        }
    }
    
    return ans;
}

lint Tools::choose(lint n, lint k){
    if(combination_cache[n][k] > 0){
        return combination_cache[n][k];
    }
    else{
        if (k > n) {
            return 0;
        }
        lint backup_n = n;
        lint backup_k = k;
        lint r = 1;
        for (lint d = 1; d <= k; ++d) {
            r *= n--;
            r /= d;
        }
        if(n <= MAX_N && k <= MAX_K){
            combination_cache[backup_n][backup_k] = r;
        }
        return r;
    }
}

lint Tools::my_factorial(lint n, lint k){
    if(my_factorial_cache[n][k] > 0){
        return my_factorial_cache[n][k];
    }
    else{
        if(k > n){
            return 0;
        }
        lint r = 1;
        for(lint i = k; i <= n; ++i){
            r *= i;
        }
        if(n <= MAX_N && k <= MAX_K){
            my_factorial_cache[n][k] = r;
        }
        return r;
    }
}

string Tools::toString(vector<unsigned> &vec){
    if(vec.empty()){
        return "";
    }
    string ans = to_string(vec[0]);
    for(unsigned i = 1; i < vec.size(); i++){
        ans += "/" + to_string(vec[i]);
    }
    return ans;
}

vector<unsigned> Tools::toVector(const string &str){
    vector<unsigned> ans;
    string c = "/";
    string::size_type pos1, pos2;
    pos2 = str.find(c);
    pos1 = 0;
    while(std::string::npos != pos2)
    {
        ans.emplace_back(stoi(str.substr(pos1, pos2-pos1)));
    
        pos1 = pos2 + c.size();
        pos2 = str.find(c, pos1);
    }
    if(pos1 != str.length())
        ans.emplace_back(stoi(str.substr(pos1)));
    
    return ans;
}

// below are special bigraphs

SpecialBigraph::SpecialBigraph(string in_path, unsigned p_value, unsigned q_value, unsigned priority_strategy, unsigned use_cost_model_flag){
    clear_everything();
    data_file_path = in_path;
    p = p_value;
    q = q_value;
    priority = priority_strategy;
    use_cost_model = use_cost_model_flag;
}

void SpecialBigraph::clear_everything(){
    largest_index_in_partition[0] = largest_index_in_partition[1] = 0;
    num_vertices = 0;
    num_edges = 0;
    result_count = 0;
    bcliques.clear();
    edges.clear();
    vertices[0].clear(); vertices[1].clear();
    vertices_in_left.clear();
    vertices_in_right.clear();
    adj_vec.clear();
}

bool SpecialBigraph::all_num(string &s) {
    for (int i = 0; i < SZ(s); i++) if ((s[i] >= '0' && s [i] <= '9') == false) return false;
    return true;
}

void SpecialBigraph::add_vertex(unsigned A, unsigned side){
    if(vertices[side].find(A) == vertices[side].end()){
        if(side == 0)
            vertices_in_left.emplace_back(A);
        else
            vertices_in_right.emplace_back(A);
        vertices[side][A] = 1;
    }
}

void SpecialBigraph::add_edge(unsigned &A, unsigned &B, unsigned &sign){
    add_vertex(A, 0);
    add_vertex(B, 1);
    if (edges.find({A, B, sign}) == edges.end()) {
        edges.insert({A, B, sign});
        num_edges++;
    }
}

void SpecialBigraph::get_index(unsigned &A, unsigned side){
    if(vertices[side].find(A) == vertices[side].end()){
        vertices[side][A] = largest_index_in_partition[side]++;
    }
    A = vertices[side][A];
}

void SpecialBigraph::read_graph(){
    freopen(data_file_path.c_str(), "r", stdin);
    string s;
    while(getline(cin, s)){
        stringstream ss;
        ss << s;
        vector <string> vec_str;
        for(string z; ss >> z; vec_str.push_back(z));
        if(SZ(vec_str) >= 2){
            bool is_all_number = true;
            for(unsigned i = 0; i < min(2, SZ(vec_str)); i++)
                is_all_number &= all_num(vec_str[i]);
            if(is_all_number){
                unsigned A, B;
                unsigned sign;
                ss.clear(); ss << vec_str[0]; ss >> A;
                ss.clear(); ss << vec_str[1]; ss >> B;
                ss.clear(); ss << vec_str[2]; ss >> sign;
               add_edge(A, B, sign);
            }
        }
    }
    vertices[0].clear();
    vertices[1].clear();
    
    n_vertices[0] = vertices_in_left.size();
    n_vertices[1] = vertices_in_right.size();
    num_vertices = n_vertices[0] + n_vertices[1];
    num_edges = edges.size();
    deg = new unsigned[num_vertices]();
    adj_vec.resize(num_vertices, vector<unsigned>());
    
    largest_index_in_partition[0] = 0;
    largest_index_in_partition[1] = n_vertices[0];
    /*for(set < pair <unsigned, unsigned> >::iterator it = edges.begin(); it != edges.end(); it++){
        unsigned A = it->first;
        unsigned B = it->second;
        get_index(A, 0);
        get_index(B, 1);
        adj_vec[A].emplace_back(B);
        adj_vec[B].emplace_back(A);
        list_of_edges.emplace_back(make_pair(A, B));
        deg[A]++;
        deg[B]++;
        
        #ifdef LARGE_BICLIQUES
        original_ids[A] = it->first;
        original_ids[B] = it->second;
        #endif
    }*/
        for (auto edge : edges) {
        unsigned A = edge[0];  
        unsigned B = edge[1];
        unsigned sign = edge[2];       
        get_index(A, 0);
        get_index(B, 1);        
        adj_vec[A].push_back(B);
        adj_vec[B].push_back(A);               
        list_of_edges.emplace_back(make_pair(A, B));         
        deg[A]++;
        deg[B]++;                      
        edge_sign[{A, B}] = sign;
        edge_sign[{B, A}] = sign;           
        #ifdef LARGE_BICLIQUES
        original_ids[A] = edge[0]; 
        original_ids[B] = edge[1]; 
        #endif                
    }
        
    #ifdef IS_DEBUGGING
    print_adj();
    
    print_edges();
    #endif
    
    cout << "end of read graph" << endl;
    cout << "#vertices = " << num_vertices << ", #left_vertices = " << n_vertices[0] << ", #right_vertices = " << n_vertices[1] << endl;
    cout << "#edges = " << num_edges << endl;
}

/*
 *
 * trim the bipartite graph such that the remaining bipartite graph is a (q,p)-core,
 * that is, recursively remove all vertices in the left partition with a degree less than q
 * and vertices in the right partition with a degree less than p.
 *
 */
void SpecialBigraph::trim_graph_by_core_bk(){
    //cout << p << " " << q << endl;
    queue<unsigned> to_remove_vertices;
    bool removed[num_vertices];
    memset(removed, false, num_vertices * sizeof(bool));
    
    // step 1: collect the initial vertices with degree less than q in left and p in right
    for(unsigned i = 0; i < num_vertices; i++){
        if((i < n_vertices[0] && deg[i] < q) || (i >= n_vertices[0] && deg[i] < p)){
            to_remove_vertices.push(i);
            removed[i] = true;
        }
    }
    
    // step 2: recursively remove all vertices with degree less than q in left and p in right, i.e., (q,p)-core
    while(!to_remove_vertices.empty()){
        unsigned vertex = to_remove_vertices.front();
        to_remove_vertices.pop();
        //cout << "remove : " << vertex << endl;
        for(int i = 0; i < deg[vertex]; i++){
            unsigned other = adj_vec[vertex][i];
            
            for(int j = 0; j < deg[other]; j++){
                if(adj_vec[other][j] == vertex){
                    adj_vec[other][j] = adj_vec[other][--deg[other]];
                    break;
                }
            }
        
            if(((other < n_vertices[0] && deg[other] < q) || (other >= n_vertices[0] && deg[other] < p)) && !removed[other]){
                to_remove_vertices.push(other);
                removed[other] = true;
            }
        }
        adj_vec[vertex].clear();
        deg[vertex] = 0;
    }
    
    #ifdef IS_DEBUGGING
    print_adj();
    #endif
    
    cout << "after trimming by core" << endl;
    
    reformat_graph();
    
    cout << "end of trim graph by core" << endl;
}

void SpecialBigraph::trim_graph_by_core(){
    //cout << p << " " << q << endl;
    
    unsigned start_idx, end_idx;
    start_idx = end_idx = 0;
    
    unsigned *to_remove_vertices = new unsigned[num_vertices];
    bool *removed = new bool[num_vertices];
    
    for(unsigned i = 0; i < num_vertices; i++){
        to_remove_vertices[i] = 0;
        removed[i] = false;
    }
    
    // step 1: collect the initial vertices with degree less than q in left and p in right
    for(unsigned i = 0; i < num_vertices; i++){
        if((i < n_vertices[0] && deg[i] < q) || (i >= n_vertices[0] && deg[i] < p)){
            to_remove_vertices[end_idx++] = i;
            removed[i] = true;
        }
    }
    
    // step 2: recursively remove all vertices with degree less than q in left and p in right, i.e., (q,p)-core
    while(start_idx != end_idx){
        unsigned vertex = to_remove_vertices[start_idx++];
        
        //cout << "remove : " << vertex << endl;
        for(int i = 0; i < adj_vec[vertex].size(); i++){
            unsigned other = adj_vec[vertex][i];
            if(!removed[other]){
                deg[other]--;
                
                if((other < n_vertices[0] && deg[other] < q) || (other >= n_vertices[0] && deg[other] < p)){
                    to_remove_vertices[end_idx++] = other;
                    removed[other] = true;
                }
            }
        }
        adj_vec[vertex].clear();
        deg[vertex] = 0;
    }
        
    for(unsigned i = 0; i < num_vertices; i++){
        if(!removed[i]){
            vector<unsigned> new_vec(deg[i]);
            unsigned idx = 0;
            for(unsigned j = 0; j < adj_vec[i].size(); j++){
                if(!removed[adj_vec[i][j]]){
                    new_vec[idx++] = adj_vec[i][j];
                }
            }
            adj_vec[i].clear();
            adj_vec[i] = new_vec;
        }
    }
    
    delete[] to_remove_vertices;
    delete[] removed;
    
    #ifdef IS_DEBUGGING
    print_adj();
    #endif
    
    cout << "after trimming by core" << endl;
    
    reformat_graph();
    
    cout << "end of trim graph by core" << endl;
}

void SpecialBigraph::trim_graph_by_two_hop_bk(){
    
    unsigned *common_neig_count = new unsigned[num_vertices]();
    unsigned *common_neig_map = new unsigned[num_vertices]();
    unsigned *aux_array_two_neig = new unsigned[num_vertices]();
    for(unsigned i = 0; i < num_vertices; i++){     if(i%1000==0){cout << i << endl;}
        unsigned idx = 0;
        for(unsigned j = 0; j < adj_vec[i].size(); j++){
            unsigned neighbor = adj_vec[i][j];
            //if(neighbor < i){
                for(unsigned k = 0; k < adj_vec[neighbor].size(); k++){
                    unsigned two_hop_neighbor = adj_vec[neighbor][k];
                    if(two_hop_neighbor < i){
                        common_neig_map[two_hop_neighbor]++;
                        if(common_neig_map[two_hop_neighbor] == 1){
                            aux_array_two_neig[idx++] = two_hop_neighbor;
                        }
                    }
                    else{
                        break;
                    }
                }
            //}
            //else{
            //    break;
            //}
        }
        for(unsigned j = 0; j < idx; j++){
            unsigned two_hop_neighbor = aux_array_two_neig[j];
            if((i < n_vertices[0] && common_neig_map[two_hop_neighbor] >= q) || (i >= n_vertices[0] && common_neig_map[two_hop_neighbor] >= p)){
                common_neig_count[i]++;
                common_neig_count[two_hop_neighbor]++;
            }
            common_neig_map[two_hop_neighbor] = 0;
        }
    }
    
    cout << "count common neighbors" << endl;
    
    for(unsigned i = 0; i < num_vertices; i++){
        if((i < n_vertices[0] && common_neig_count[i] < p - 1) || (i >= n_vertices[0] && common_neig_count[i] < q - 1)){
            for(unsigned j = 0; j < deg[i]; j++){
                unsigned other = adj_vec[i][j];
                for(unsigned k = 0; k < deg[other]; k++){
                    if(adj_vec[other][k] == i){
                        adj_vec[other][k] = adj_vec[other][--deg[other]];
                        break;
                    }
                }
            }
            adj_vec[i].clear();
            deg[i] = 0;
        }
    }
    delete[] common_neig_count;
    delete[] common_neig_map;
    delete[] aux_array_two_neig;
    
    #ifdef IS_DEBUGGING
    print_adj();
    #endif
    
    reformat_graph();
    
    cout << "end of trim graph by two hop neighbors" << endl;
}

void SpecialBigraph::trim_graph_by_two_hop(){
    
    unsigned array_size = n_vertices[0];
    
    unsigned *common_neig_count = new unsigned[array_size]();
    unsigned *common_neig_map = new unsigned[array_size]();
    unsigned *aux_array_two_neig = new unsigned[array_size]();
    for(unsigned i = 0; i < array_size; i++){
        unsigned idx = 0;
        for(unsigned j = 0; j < adj_vec[i].size(); j++){
            unsigned neighbor = adj_vec[i][j];
            for(unsigned k = 0; k < adj_vec[neighbor].size(); k++){
                unsigned two_hop_neighbor = adj_vec[neighbor][k];
                if(two_hop_neighbor < i){
                    common_neig_map[two_hop_neighbor]++;
                    if(common_neig_map[two_hop_neighbor] == 1){
                        aux_array_two_neig[idx++] = two_hop_neighbor;
                    }
                }
                else{
                    break;
                }
            }
        }
        for(unsigned j = 0; j < idx; j++){
            unsigned two_hop_neighbor = aux_array_two_neig[j];
            if((i < n_vertices[0] && common_neig_map[two_hop_neighbor] >= q) || (i >= n_vertices[0] && common_neig_map[two_hop_neighbor] >= p)){
                common_neig_count[i]++;
                common_neig_count[two_hop_neighbor]++;
            }
            common_neig_map[two_hop_neighbor] = 0;
        }
    }
    
    cout << "count common neighbors" << endl;
    
    for(unsigned i = 0; i < array_size; i++){
        if((i < n_vertices[0] && common_neig_count[i] < p - 1) || (i >= n_vertices[0] && common_neig_count[i] < q - 1)){
            for(unsigned j = 0; j < deg[i]; j++){
                unsigned other = adj_vec[i][j];
                for(unsigned k = 0; k < deg[other]; k++){
                    if(adj_vec[other][k] == i){
                        adj_vec[other][k] = adj_vec[other][--deg[other]];
                        break;
                    }
                }
            }
            adj_vec[i].clear();
            deg[i] = 0;
        }
    }
    delete[] common_neig_count;
    delete[] common_neig_map;
    delete[] aux_array_two_neig;
    
    #ifdef IS_DEBUGGING
    print_adj();
    #endif
    
    reformat_graph();
    
    cout << "end of trim graph by two hop neighbors" << endl;
}

void SpecialBigraph::reformat_graph(){
    // re-format the bipartite graph since we might have removed some vertices
    edges.clear();
    for(unsigned i = 0; i < n_vertices[0]; i++){
        for(unsigned j = 0; j < deg[i]; j++){
            //edges.insert(make_pair(i, adj_vec[i][j]));
            edges.insert({i, adj_vec[i][j], edge_sign[{i, adj_vec[i][j]}]});
        }
    }
    num_edges = edges.size();
    
    unsigned removed_count[2];
    removed_count[0] = removed_count[1] = 0;
    unsigned side;
    for(unsigned i = 0; i < num_vertices; i++){
        if(deg[i] == 0){
            side = i < n_vertices[0] ? 0 : 1;
            removed_count[side]++;
        }
    }
    
    n_vertices[0] = n_vertices[0] - removed_count[0];
    n_vertices[1] = n_vertices[1] - removed_count[1];
    
    num_vertices = n_vertices[0] + n_vertices[1];
    
    list_of_edges.clear();
    for(unsigned i = 0; i < adj_vec.size(); i++){
        adj_vec[i].clear();
    }
    adj_vec.clear();
    
    //cout << num_vertices << endl;
    
    vertices[0].clear();
    vertices[1].clear();
    delete[] deg;
    deg = new unsigned[num_vertices];
    memset(deg, 0, num_vertices * sizeof(unsigned));
    adj_vec.resize(num_vertices, vector<unsigned>());
    
    largest_index_in_partition[0] = 0;
    largest_index_in_partition[1] = n_vertices[0];
    
    #ifdef LARGE_BICLIQUES
    unordered_map<unsigned, unsigned> tmp_ids_map;
    #endif
    /* for(set < pair <unsigned, unsigned> >::iterator it = edges.begin(); it != edges.end(); it++){
        unsigned A = it->first;
        unsigned B = it->second;
        
        //cout << A << " " << B << endl;
        
        get_index(A, 0);
        get_index(B, 1);
        
        //cout << "new : " << A << " " << B << endl;
        
        adj_vec[A].emplace_back(B);
        adj_vec[B].emplace_back(A);
        list_of_edges.emplace_back(make_pair(A, B));
        deg[A]++;
        deg[B]++;
        
        #ifdef LARGE_BICLIQUES
        tmp_ids_map[A] = original_ids[it->first];
        tmp_ids_map[B] = original_ids[it->second];
        #endif
    }*/
    for (auto edge : edges) {
        unsigned A = edge[0];  
        unsigned B = edge[1];
        unsigned sign = edge[2];       
        get_index(A, 0);
        get_index(B, 1);        
        adj_vec[A].push_back(B);
        adj_vec[B].push_back(A);
        list_of_edges.emplace_back(make_pair(A, B));                              
        deg[A]++;
        deg[B]++;                      
        edge_sign[{A, B}] = sign;
        edge_sign[{B, A}] = sign;    
        #ifdef LARGE_BICLIQUES
        tmp_ids_map[A] = original_ids[edge[0]];
        tmp_ids_map[B] = original_ids[edge[1]];
        #endif                
    }
    #ifdef LARGE_BICLIQUES
    original_ids = tmp_ids_map;
    //print_map(original_ids);
    #endif
    
    for(unsigned i = 0; i < num_vertices; i++){
        sort(adj_vec[i].begin(), adj_vec[i].end());
    }
    
    #ifdef IS_DEBUGGING
    print_adj();
    
    print_edges();
    #endif
    
    cout << "end of reformat graph" << endl;
    
    cout << "#vertices = " << num_vertices << ", #left_vertices=" << n_vertices[0] << ", #right_vertices=" << n_vertices[1] << endl;
    cout << "#edges = " << edges.size() << endl;
}

void SpecialBigraph::collect_two_hop_adj(){
    unsigned array_size = n_vertices[0];
    
    two_hop_adj_maxsize = new unsigned[array_size];
    two_hop_adj_vec = new unsigned*[array_size];
    for(unsigned i = 0; i < array_size; i++){
        two_hop_adj_maxsize[i] = NTWOHOPS;
        two_hop_adj_vec[i] = new unsigned[two_hop_adj_maxsize[i]];
    }
    two_hop_adj_size = new unsigned[array_size]();
    
    unsigned *common_neig_map = new unsigned[array_size]();
    unsigned *aux_array_two_neig = new unsigned[array_size]();
    
    for(unsigned i = 0; i < array_size; i++){
        unsigned idx = 0;
        for(unsigned j = 0; j < adj_vec[i].size(); j++){
            unsigned neighbor = adj_vec[i][j];
            for(unsigned k = 0; k < adj_vec[neighbor].size(); k++){
                unsigned two_hop_neighbor = adj_vec[neighbor][k];
                if(two_hop_neighbor < i){
                    common_neig_map[two_hop_neighbor]++;
                    if(common_neig_map[two_hop_neighbor] == 1){
                        aux_array_two_neig[idx++] = two_hop_neighbor;
                    }
                }
                else{
                    break;
                }
            }
        }
        
        for(unsigned j = 0; j < idx; j++){
            unsigned two_hop_neighbor = aux_array_two_neig[j];
            if(common_neig_map[two_hop_neighbor] >= q){
                if(two_hop_adj_size[two_hop_neighbor] >= two_hop_adj_maxsize[two_hop_neighbor]){
                    //two_hop_adj_maxsize[two_hop_neighbor] += NTWOHOPS;
                    two_hop_adj_maxsize[two_hop_neighbor] *= 2;
                    unsigned *temp_array = new unsigned[two_hop_adj_maxsize[two_hop_neighbor]];
                    memcpy(temp_array, two_hop_adj_vec[two_hop_neighbor], sizeof(unsigned)*two_hop_adj_size[two_hop_neighbor]);
                    delete[] two_hop_adj_vec[two_hop_neighbor];
                    two_hop_adj_vec[two_hop_neighbor] = temp_array;
                }
                two_hop_adj_vec[two_hop_neighbor][two_hop_adj_size[two_hop_neighbor]++] = i;
            }
            common_neig_map[two_hop_neighbor] = 0;
        }
    }

    delete[] common_neig_map;
    delete[] aux_array_two_neig;
}

void SpecialBigraph::collect_two_hop_adj_bk(){
    #ifdef TRIM_BY_TWO_HOP_NEIGHBORS
    unsigned array_size = num_vertices;
    #else
    unsigned array_size = n_vertices[0];
    #endif
    
    two_hop_adj_maxsize = new unsigned[array_size];
    two_hop_adj_vec = new unsigned*[array_size];
    for(unsigned i = 0; i < array_size; i++){
        two_hop_adj_maxsize[i] = NTWOHOPS;
        two_hop_adj_vec[i] = new unsigned[two_hop_adj_maxsize[i]];
    }
    two_hop_adj_size = new unsigned[array_size]();
    
    unsigned *common_neig_map = new unsigned[array_size]();
    unsigned *aux_array_two_neig = new unsigned[array_size]();
    
    #ifdef TRIM_BY_TWO_HOP_NEIGHBORS
    unsigned *common_neig_count = new unsigned[array_size]();
    #endif
    //for(unsigned i = 0; i < n_vertices[0]; i++){
    for(unsigned i = 0; i < array_size; i++){
        unsigned idx = 0;
        for(unsigned j = 0; j < adj_vec[i].size(); j++){
            unsigned neighbor = adj_vec[i][j];
            for(unsigned k = 0; k < adj_vec[neighbor].size(); k++){
                unsigned two_hop_neighbor = adj_vec[neighbor][k];
                if(two_hop_neighbor < i){
                    common_neig_map[two_hop_neighbor]++;
                    if(common_neig_map[two_hop_neighbor] == 1){
                        aux_array_two_neig[idx++] = two_hop_neighbor;
                    }
                }
                else{
                    break;
                }
            }
        }
        
        for(unsigned j = 0; j < idx; j++){
            unsigned two_hop_neighbor = aux_array_two_neig[j];
            #ifdef TRIM_BY_TWO_HOP_NEIGHBORS
            if((i < n_vertices[0] && common_neig_map[two_hop_neighbor] >= q) || (i >= n_vertices[0] && common_neig_map[two_hop_neighbor] >= p)){
            #else
            if(common_neig_map[two_hop_neighbor] >= q){
            #endif
                #ifdef TRIM_BY_TWO_HOP_NEIGHBORS
                if(two_hop_adj_size[i] >= two_hop_adj_maxsize[i]){
                    two_hop_adj_maxsize[i] *= 2;
                    unsigned *temp_array = new unsigned[two_hop_adj_maxsize[i]];
                    memcpy(temp_array, two_hop_adj_vec[i], sizeof(unsigned)*two_hop_adj_size[i]);
                    delete[] two_hop_adj_vec[i];
                    two_hop_adj_vec[i] = temp_array;
                }
                two_hop_adj_vec[i][two_hop_adj_size[i]++] = two_hop_neighbor;
                
                common_neig_count[i]++;
                common_neig_count[two_hop_neighbor]++;
                #endif
                
                if(two_hop_adj_size[two_hop_neighbor] >= two_hop_adj_maxsize[two_hop_neighbor]){
                    //two_hop_adj_maxsize[two_hop_neighbor] += NTWOHOPS;
                    two_hop_adj_maxsize[two_hop_neighbor] *= 2;
                    unsigned *temp_array = new unsigned[two_hop_adj_maxsize[two_hop_neighbor]];
                    memcpy(temp_array, two_hop_adj_vec[two_hop_neighbor], sizeof(unsigned)*two_hop_adj_size[two_hop_neighbor]);
                    delete[] two_hop_adj_vec[two_hop_neighbor];
                    two_hop_adj_vec[two_hop_neighbor] = temp_array;
                }
                two_hop_adj_vec[two_hop_neighbor][two_hop_adj_size[two_hop_neighbor]++] = i;
                
            }
            common_neig_map[two_hop_neighbor] = 0;
        }
    }
    
    #ifdef TRIM_BY_TWO_HOP_NEIGHBORS
    for(unsigned i = 0; i < num_vertices; i++){
        if((i < n_vertices[0] && common_neig_count[i] < p-1) || (i >= n_vertices[0] && common_neig_count[i] < q-1)){
            for(unsigned j = 0; j < deg[i]; j++){
                unsigned other = adj_vec[i][j];
                for(unsigned k = 0; k < deg[other]; k++){
                    if(adj_vec[other][k] == i){
                        adj_vec[other][k] = adj_vec[other][--deg[other]];
                        break;
                    }
                }
            }
            adj_vec[i].clear();
            deg[i] = 0;
        }
    }
    #endif
    
    delete[] common_neig_map;
    delete[] aux_array_two_neig;
    #ifdef TRIM_BY_TWO_HOP_NEIGHBORS
    delete[] common_neig_count;
    #endif
}
    
bool SpecialBigraph::prepare_graph(){
    #ifdef USE_CORE_REDUCTION
    trim_graph_by_core();
    #endif
    
    //trim_graph_by_two_hop();
    //print_deg();
    
    if(n_vertices[0] == 0 || n_vertices[1] == 0){
        cout << "No results because the graph is pruned by core" << endl;
        return false;
    }
    
    if(estimate_cost(0) < estimate_cost(1)){
        anchor_left = true;
    }
    else{
        anchor_left = false;
    }
//    anchor_left = 1;
    if(use_cost_model == 0){
        if(anchor_left == true)
            anchor_left = false;
        else
            anchor_left = true;
    }
  //   anchor_left = 1;
    cout << "anchor_left = " << anchor_left << endl;
    
    sort_vertices(priority);
    
    #ifdef IS_DEBUGGING
    print(all_vertices);
    #endif
    
    cout << "finish sorting vertices" << endl;
    
    unsigned id = 0;
    for(vector<unsigned>::iterator it = all_vertices.begin(); it != all_vertices.end(); it++){
        vertexids[*it] = id++;
    }
    
    // sort the graph by the rank of vertices
    for(unsigned i = 0; i < adj_vec.size(); i++){
        adj_vec[i].clear();
    }
    adj_vec.clear();
    delete[] deg;
    deg = new unsigned[num_vertices]();
    adj_vec.resize(num_vertices, vector<unsigned>());
    
    #ifdef LARGE_BICLIQUES
    unordered_map<unsigned, unsigned> tmp_ids_map;
    #endif
    /*for(vector< pair<unsigned, unsigned> >::iterator it = list_of_edges.begin(); it != list_of_edges.end(); it++){
        unsigned A = vertexids[it->first];
        unsigned B = vertexids[it->second];

        adj_vec[A].emplace_back(B);
        adj_vec[B].emplace_back(A);
        deg[A]++;
        deg[B]++;
        
        #ifdef LARGE_BICLIQUES
        tmp_ids_map[A] = original_ids[it->first];
        tmp_ids_map[B] = original_ids[it->second];
        #endif
    }*/
       for (auto edge : edges) {        
        unsigned A = edge[0];  
        unsigned B = edge[1];
        unsigned sign = edge[2];       
        get_index(A, 0);
        get_index(B, 1);        
        adj_vec[A].push_back(B);
        adj_vec[B].push_back(A);                                       
        deg[A]++;
        deg[B]++;                      
        edge_sign[{A, B}] = sign;
        edge_sign[{B, A}] = sign; 
        
        #ifdef LARGE_BICLIQUES
        tmp_ids_map[A] = original_ids[edge[0]];
        tmp_ids_map[B] = original_ids[edge[1]];
        #endif           
    }
    #ifdef LARGE_BICLIQUES
    original_ids = tmp_ids_map;
    //print_map(original_ids);
    #endif
    
    if(!anchor_left){
        unsigned tmp_num = n_vertices[0];
        n_vertices[0] = n_vertices[1];
        n_vertices[1] = tmp_num;
        
        unsigned tmp_value = p;
        p = q;
        q = tmp_value;
    }
    
    for(unsigned i = 0; i < num_vertices; i++){
        sort(adj_vec[i].begin(), adj_vec[i].end());
    }
    
    collect_two_hop_adj();
    for(unsigned i = 0; i < n_vertices[0]; i++){
        sort(two_hop_adj_vec[i], two_hop_adj_vec[i] + two_hop_adj_size[i]);
    }
    
    #ifdef IS_DEBUGGING
    cout << "adj after preparing" << endl;
    print_adj();
    
    print_two_hop_adj();
    #endif
    return true;
}


double SpecialBigraph::estimate_cost(unsigned side){
    srand (time(NULL));
    
    unsigned num_rounds = ceil(num_vertices * SAMPLE_RATE);
    
    lint total_two_hop_deg = 0;
    lint max_two_hop_deg = 0;
    
    unsigned *common_neig_map = new unsigned[num_vertices]();
    unsigned *aux_array_two_neig = new unsigned[num_vertices]();
    unsigned offset = side == 0 ? 0 : n_vertices[0];
    unsigned common_neig_threshold = side == 0 ? q : p;
    
    for(unsigned r = 0; r < num_rounds; r++){
        lint estimated_two_hop_deg = 0;
        unsigned i = rand() % n_vertices[side] + offset;
        unsigned idx = 0;
        for(unsigned j = 0; j < adj_vec[i].size(); j++){
            unsigned neighbor = adj_vec[i][j];
            for(unsigned k = 0; k < adj_vec[neighbor].size(); k++){
                unsigned two_hop_neighbor = adj_vec[neighbor][k];
                if(two_hop_neighbor < i){
                    common_neig_map[two_hop_neighbor]++;
                    if(common_neig_map[two_hop_neighbor] == 1){
                        aux_array_two_neig[idx++] = two_hop_neighbor;
                    }
                }
                else{
                    break;
                }
            }
        }
    
        for(unsigned j = 0; j < idx; j++){
            unsigned two_hop_neighbor = aux_array_two_neig[j];
            if(common_neig_map[two_hop_neighbor] >= common_neig_threshold){
                estimated_two_hop_deg += 1;
            }
            common_neig_map[two_hop_neighbor] = 0;
        }
        
        max_two_hop_deg = max_two_hop_deg < estimated_two_hop_deg ? estimated_two_hop_deg : max_two_hop_deg;
        total_two_hop_deg = total_two_hop_deg + estimated_two_hop_deg * n_vertices[side];
    }
    
    total_two_hop_deg = total_two_hop_deg / num_rounds;
    cout << "estimated_total_two_hop_deg[" << side << "]=" << total_two_hop_deg << ", estimated_avg_two_hop_deg[" << side << "]=" << total_two_hop_deg / n_vertices[side] << ", max_two_hop_deg[" << side << "]=" << max_two_hop_deg << endl;
    
    lint avg_two_hop_deg = max(2, total_two_hop_deg / n_vertices[side]);  // we let avg_two_hop_deg be at least 2 to deal with corner case
    lint pq_value = side == 0? p:q;
    double totalCost = total_two_hop_deg * pow(avg_two_hop_deg, pq_value-2);
    cout << "totalCost = " << totalCost << endl;
    
    delete[] common_neig_map;
    delete[] aux_array_two_neig;
    return totalCost;
}
 

void SpecialBigraph::find_combinations(vector< vector<unsigned> > &combs, lint &comb_count, vector<unsigned> &seed_vertices, vector<unsigned> &comb, unsigned beg_offset, unsigned curr_depth, unsigned total_depth){
    //comb用于临时存储结果。len(comb)==total_depth；beg_offset为左侧游标，初始值取0；
    // total_depth是取出个数；curr_depth用于指示递归深度，初始值取total_depth）
    unsigned N = seed_vertices.size();
    if (curr_depth == 0) {
        #ifndef COUNT_ONLY
        combs.emplace_back(comb);
        #endif
        comb_count++;
        return;
    }
    for (unsigned i = beg_offset; i < N; i++){
        comb[total_depth-curr_depth] = seed_vertices[i];
        find_combinations(combs, comb_count, seed_vertices, comb, i + 1, curr_depth - 1, total_depth);
    }
}


void SpecialBigraph::sort_vertices(unsigned strategy){
    switch (strategy) {
        case 0: {// random vertex order
            cout << "random vertex order is applied..." << endl;
            
            all_vertices.resize(num_vertices);
            for(unsigned i = 0; i < num_vertices; i++){
                all_vertices[i] = i;
            }
            
            break;
        }
        case 1: {// degree vertex order
            cout << "degree vertex order is applied..." << endl;
            
            //cout << "num_vertices = " << num_vertices << endl;
            
            vector<VertexDegree> verdegs(num_vertices);
            for(unsigned i = 0; i < num_vertices; i++){
                VertexDegree vd(i, deg[i]);
                verdegs[i] = vd;
            }
            sort(verdegs.begin(), verdegs.end());
            
            all_vertices.resize(num_vertices);
            for(unsigned i = 0; i < num_vertices; i++){
                all_vertices[i] = verdegs[i].vertex;
            }
            
            break;
        }
        case 2:{ // core vertex order:
        cout << "core vertex order is applied..." << endl;
            
            unsigned *to_remove_vertices = new unsigned[num_vertices];
            bool *removed = new bool[num_vertices];
            
            all_vertices.resize(num_vertices);
            unsigned idx = num_vertices;
            for(unsigned i = 0; i < num_vertices; i++){
                to_remove_vertices[i] = 0;
                removed[i] = false;
            }
            
            unsigned p_value = p;
            unsigned q_value = q;
            
            unsigned start_idx, end_idx;
            start_idx = end_idx = 0;
            while(idx > 0){
                for(unsigned i = 0; i < end_idx; i++){
                    to_remove_vertices[i] = 0;
                }
                start_idx = end_idx = 0;
                
                for(unsigned i = 0; i < num_vertices; i++){
                    if(((i < n_vertices[0] && deg[i] < q_value) || (i >= n_vertices[0] && deg[i] < p_value)) && !removed[i]){
                        to_remove_vertices[end_idx++] = i;
                        removed[i] = true;
                        all_vertices[--idx] = i;
                    }
                }
                
                while(start_idx != end_idx){
                    unsigned vertex = to_remove_vertices[start_idx++];
     
                    for(int i = 0; i < deg[vertex]; i++){
                        unsigned other = adj_vec[vertex][i];
                        
                        for(int j = 0; j < deg[other]; j++){
                            if(adj_vec[other][j] == vertex){
                                unsigned tmp = adj_vec[other][j];
                                adj_vec[other][j] = adj_vec[other][--deg[other]];
                                adj_vec[other][deg[other]] = tmp;
                                break;
                            }
                        }
                        
                        if(((other < n_vertices[0] && deg[other] < q_value) || (other >= n_vertices[0] && deg[other] < p_value)) && !removed[other]){
                            to_remove_vertices[end_idx++] = other;
                            removed[other] = true;
                            all_vertices[--idx] = other;
                        }
                    }
                    deg[vertex] = 0;
                }
                p_value++;
                q_value++;
                
            }
            delete[] to_remove_vertices;
            delete[] removed;
            break;
        }
        default:{
            cout << "Please select the following vertex ordering: 0-random, 1-degree, 2-core" << endl;
            return;
        }
    }
    vector<unsigned> left_vertices_tmp(n_vertices[0]);
    vector<unsigned> right_vertices_tmp(n_vertices[1]);
    unsigned left_id = 0;
    unsigned right_id = 0;
    for(unsigned i = 0; i < all_vertices.size(); i++){
        if(all_vertices[i] < n_vertices[0]){
            left_vertices_tmp[left_id++] = all_vertices[i];
        }
        else{
            right_vertices_tmp[right_id++] = all_vertices[i];
        }
    }
    
    all_vertices.clear();
    if(anchor_left){
        all_vertices = left_vertices_tmp;
        all_vertices.insert(all_vertices.end(), right_vertices_tmp.begin(), right_vertices_tmp.end());
    }
    else{
        all_vertices = right_vertices_tmp;
        all_vertices.insert(all_vertices.end(), left_vertices_tmp.begin(), left_vertices_tmp.end());
    }
}

void SpecialBigraph::listing_cliques(){
    unsigned start_idx, max_d, max_two_hop_d, tmp_ns, e, two_hop_e;
    unsigned *tmp_sub, *tmp_two_hop_d, *tmp_two_hop_sub;
    unsigned *tmp_lab;
    
    //if(p > q){}
    //cout << "p=" << p << endl;
    //cout << "q=" << q << endl;
    n = n_vertices[0];
    
    d = new unsigned[n];
    tmp_two_hop_d = new unsigned[n];
    
    e = two_hop_e = 0;
    for(unsigned i = 0; i < n; i++){
        d[i] = adj_vec[i].size();
        e += d[i];
    }
    for(unsigned i = 0; i < n; i++){
        //tmp_two_hop_d[i] = two_hop_adj_vec[start_idx + i].size();
        tmp_two_hop_d[i] = two_hop_adj_size[i];
        two_hop_e += tmp_two_hop_d[i];
    }
    
    
    
    
    ns = new unsigned[p+1];
    
    cd = new unsigned[n+1];
    adj = new unsigned[e];
    two_hop_d = new unsigned*[p+1];
    two_hop_cd = new unsigned[n+1];
    two_hop_adj = new unsigned[two_hop_e];
    lab = new unsigned[n];
    sub = new unsigned*[p+1];
    op_vertices = new unsigned*[p+1];
    op_size = new unsigned[p+1];
    result_count = 0;
    
    
    tmp_ns = 0;
    cd[0] = 0;
    two_hop_cd[0] = 0;
    max_d = 0;
    max_two_hop_d = 0;
    tmp_sub = new unsigned[n];
    
    for(unsigned i = 1; i < n+1; i++){
        cd[i] = cd[i-1] + d[i-1];
        max_d = (max_d > d[i-1])?max_d:d[i-1];
        two_hop_cd[i] = two_hop_cd[i-1] + tmp_two_hop_d[i-1];
        max_two_hop_d = (max_two_hop_d > tmp_two_hop_d[i-1])?max_two_hop_d:tmp_two_hop_d[i-1];
        tmp_sub[tmp_ns++] = i-1;
        lab[i-1] = p;
    }
        
    for(unsigned i = 0; i < n; i++){
        for(unsigned j = 0; j < adj_vec[i].size(); j++){
            adj[cd[i] + j] = adj_vec[i][j];
        }
    }
    
    //for(unsigned i = 0; i < e; i++){
    //    cout << adj[i] << " ";
    //}
    //cout << endl;
    
    for(unsigned i = 0; i < n; i++){
        for(unsigned j = 0; j < two_hop_adj_size[i]; j++){
            two_hop_adj[two_hop_cd[i] + j] = two_hop_adj_vec[i][j];
        }
    }
    
    //for(unsigned i = 0; i < two_hop_e; i++){
    //    cout << two_hop_adj[i] << " ";
    //}
    //cout << endl;
        
    for(unsigned i = 1; i < p; i++){
        two_hop_d[i] = new unsigned[n];
        sub[i] = new unsigned[max_two_hop_d];
        op_vertices[i] = new unsigned[max_d];
    }
    ns[p] = tmp_ns;
    two_hop_d[p] = tmp_two_hop_d;
    sub[p] = tmp_sub;
    op_vertices[p] = new unsigned[max_d];
    
    cout << "construct graph done" << endl;
    clique_vertices_in_left.resize(p);
    
    pqclique(p);
    cout << "total_count = " << total_count << endl;
}



string SpecialBigraph::get_complement(const string& bit_string) {
    string complement;

    // Iterate through the bit string and flip each bit
    for (char bit : bit_string) {
        if (bit == '0') {
            complement += '1';
        } else if (bit == '1') {
            complement += '0';
        }
    }

    return complement;
}



void SpecialBigraph::pqclique(unsigned l){
    //cout << "ns[" << l << "]=" << ns[l] << endl;
                    int two_three = 0;
                int two_four = 0;
                int three_three = 0;
    unsigned a,i,j,k,end,u,v,w;
    if(l == 2){
        
        for(i = 0; i < ns[2]; i++){
            u = sub[2][i];
            
            //if(u % 1000 == 0){
            //    cout << "u=" << u << endl;
            
            //}
            
            //clique_vertices_in_left[1] = u;
            clique_vertices_in_left[p-2] = u;
            
            op_size[2] = 0;
            end = cd[u] + d[u];
            if(p <= 2){
                for(j = cd[u]; j < end; j++){
                    op_vertices[2][op_size[2]++] = adj[j];
                }
            }
            else{
                j = 0;
                k = cd[u];
                while(j < op_size[3] && k < cd[u] + d[u]){
                    if(op_vertices[3][j] == adj[k]){
                        op_vertices[2][op_size[2]++] = adj[k];
                        j++;
                        k++;
                    }
                    else if(op_vertices[3][j] < adj[k]){
                        j++;
                    }
                    else{
                        k++;
                    }
                }
            }
            
            if(op_size[l] < q){
                continue;
            }
            
            end = two_hop_cd[u] + two_hop_d[2][u];
            for(a = two_hop_cd[u]; a < end; a++){
                v = two_hop_adj[a];
                
                //clique_vertices_in_left[0] = v;
                clique_vertices_in_left[p-1] = v;
                
                op_size[1] = 0;
                
                j = 0;
                k = cd[v];
                while(j < op_size[2] && k < cd[v] + d[v]){
                    if(op_vertices[2][j] == adj[k]){
                        //right_count++;
                        op_vertices[1][op_size[1]++] = adj[k];
                        j++;
                        k++;
                    }
                    else if(op_vertices[2][j] < adj[k]){
                        j++;
                    }
                    else{
                        k++;
                    }
                }
                if(op_size[1] < q){
                    continue;
                }
                #ifdef COUNT_ONLY
                result_count += Tools::choose(op_size[1], q);
                #else
                vector<unsigned> seed_vertices(op_size[1]);
                for(j = 0; j < op_size[1]; j++){
                    seed_vertices[j] = op_vertices[1][j];
                }
                #ifdef LARGE_BICLIQUES
                //large_bcliques.push_back(make_pair(clique_vertices_in_left, seed_vertices));
                string left_str = Tools::toString(seed_vertices);
                if(large_bcliques_map.find(left_str) != large_bcliques_map.end()){
                    //print(large_bcliques_map[left_str]);
                    //print(clique_vertices_in_left);
                    large_bcliques_map[left_str] = Tools::merge(large_bcliques_map[left_str], clique_vertices_in_left);
                }
                else{
                    large_bcliques_map[left_str] = clique_vertices_in_left;
                }
                #else
                lint comb_count = 0;
                vector< vector<unsigned> > combinations;
                unsigned comb_size = q;

                vector<unsigned> temp_comb(comb_size);
                find_combinations(combinations, comb_count, seed_vertices, temp_comb, 0, comb_size, comb_size);           
                  for (vector<vector<unsigned>>::iterator it = combinations.begin(); it != combinations.end(); it++) {
										
				    map<pair<string,string>, int> mp;
					for (size_t i = 0; i < (*it).size(); ++i) {
						int v = (*it)[i];
						string str = "";
						for(int j = 0; j < clique_vertices_in_left.size(); j++) {
							str += to_string(edge_sign[{clique_vertices_in_left[j], v}]);
						}
						pair<string, string> p;
						if(str.compare(get_complement(str)) > 0) {
							p = make_pair(str, get_complement(str));
						}
						else {
							p = make_pair(get_complement(str), str);
						}
						mp[p]++;
					}
					for(auto it_map = mp.begin(); it_map != mp.end(); it_map++) {
						if(it_map->second == q)
							two_three++;		
					
					}
				}
				
				
				
				

                #endif
                #endif
                
            }
            
        }
//        cout<<"two_three =   "<<two_three<<endl;
		total_count += two_three;
        return;
    }
    
    for(i = 0; i < ns[l]; i++){
        u = sub[l][i];
        //clique_vertices_in_left[l-1] = u;
        clique_vertices_in_left[p-l] = u;
        //cout << "u[" << l << "]=" << u << endl;
        // to handle opposite vertices;
        op_size[l] = 0;
        if(l == p){
            // op_vertices[p] is simply all adj vertices of u
            end = cd[u] + d[u];
            for(j = cd[u]; j < end; j++){
                op_vertices[l][op_size[l]++] = adj[j];
            }
        }
        else{
            j = 0;
            k = cd[u];
            while(j < op_size[l+1] && k < cd[u] + d[u]){
                if(op_vertices[l+1][j] == adj[k]){
                    op_vertices[l][op_size[l]++] = adj[k];
                    j++;
                    k++;
                }
                else if(op_vertices[l+1][j] < adj[k]){
                    j++;
                }
                else{
                    k++;
                }
            }
        }
        
        if(op_size[l] < q){
            continue;
        }
        
        ns[l-1] = 0;
        end = two_hop_cd[u] + two_hop_d[l][u];
        //cout << "two_hop_cd[" << u << "] = " << two_hop_cd[u] << endl;
        //cout << "two_hop_d[" << l << "][" << u << "] = " << two_hop_d[l][u] << endl;
        for(j = two_hop_cd[u]; j < end; j++){
            v = two_hop_adj[j];     //cout << "v=" << v << endl;
            if(lab[v] == l){
                lab[v] = l-1;
                sub[l-1][ns[l-1]++] = v;
                two_hop_d[l-1][v] = 0;
            }
        }
        for(j = 0; j < ns[l-1]; j++){
            v = sub[l-1][j];
            end = two_hop_cd[v] + two_hop_d[l][v];
            for(k = two_hop_cd[v]; k < end; k++){
                w = two_hop_adj[k];
                if(lab[w] == l-1){
                    two_hop_d[l-1][v]++;
                }
                else{
                    two_hop_adj[k--] = two_hop_adj[--end];
                    two_hop_adj[end] = w;
                }
            }
        }
        
        pqclique(l-1);
        
        for(j = 0; j < ns[l-1]; j++){
            v = sub[l-1][j];
            lab[v] = l;
        }
    }
}
    
void SpecialBigraph::count_butterflies(){
    if(estimate_cost(0) < estimate_cost(1)){
        anchor_left = true;
    }
    else{
        anchor_left = false;
    }
    
    if(use_cost_model == 0){
        if(anchor_left == true)
            anchor_left = false;
        else
            anchor_left = true;
    }
    
    cout << "anchor_left = " << anchor_left << endl;
    
    unsigned start_idx, end_idx;
    
    start_idx = anchor_left==true?n_vertices[0]:0;
    end_idx = anchor_left==true?num_vertices:n_vertices[0];
    for(unsigned i = start_idx; i < end_idx; i++){
        sort(adj_vec[i].begin(), adj_vec[i].end());
    }
    
    vector <unsigned> hashmap_C(num_vertices);
    vector <unsigned> aux_array_two_neighboorhood(num_vertices);
    start_idx = anchor_left==true?0:n_vertices[0];
    end_idx = anchor_left==true?n_vertices[0]:num_vertices;
    for(unsigned i = start_idx; i < end_idx; i++){ //cout << "i=" << i << endl;
        unsigned idx = 0;
        for(unsigned j = 0; j < adj_vec[i].size(); j++){
            unsigned neighbor = adj_vec[i][j];          //cout << "neighbor=" << neighbor << endl;
            for(unsigned k = 0; k < adj_vec[neighbor].size(); k++){
                unsigned two_hop_neighbor = adj_vec[neighbor][k];        //cout << "two_hop_neig" << two_hop_neighbor << endl;
                if(two_hop_neighbor < i){
                    result_count += hashmap_C[two_hop_neighbor]; //cout << result_count << endl;
                    hashmap_C[two_hop_neighbor]++;
                    if(hashmap_C[two_hop_neighbor] == 1){
                        aux_array_two_neighboorhood[idx++] = two_hop_neighbor;
                    }
                }
                else break;
            }
        }
        for(unsigned j = 0; j < idx; j++){
            hashmap_C[aux_array_two_neighboorhood[j]] = 0;
        }
        //cout << "i = " << i << ", result_count = " << result_count << endl;
    }
}
    
long SpecialBigraph::getMemoryUse(){
    int who = RUSAGE_SELF;
    struct rusage usage;
    getrusage(who, &usage);
    return usage.ru_maxrss;
}

SpecialBigraph::~SpecialBigraph(){
    delete[] deg;
    
    vertices[0].clear();
    vertices[1].clear();
    vertices_in_left.clear();
    vertices_in_right.clear();
    for(unsigned i = 0; i < adj_vec.size(); i++){
        adj_vec[i].clear();
    }
    adj_vec.clear();
    for(unsigned i = 0; i < n_vertices[0]; i++){
        delete[] two_hop_adj_vec[i];
    }
    delete[] two_hop_adj_vec;
    delete[] two_hop_adj_size;
    delete[] two_hop_adj_maxsize;
    edges.clear();
    list_of_edges.clear();
    
    delete[] ns;
    delete[] d;
    delete[] cd;
    delete[] adj;
    for(unsigned i = 1; i <= p; i++){
        delete[] two_hop_d[i];
        delete[] sub[i];
        delete[] op_vertices[i];
    }
    delete[] two_hop_d;
    delete[] two_hop_cd;
    delete[] two_hop_adj;
    delete[] lab;
    delete[] sub;
    delete[] op_vertices;
    delete[] op_size;
    
    
}


// the following are tool functions

void SpecialBigraph::print(vector<unsigned> vec){
    for(vector<unsigned>::iterator it = vec.begin(); it != vec.end(); it++){
        cout << *it << " ";
    }
    cout << endl;
}

void SpecialBigraph::print_adj(){
    for(unsigned i = 0; i < num_vertices; i++){
        cout << "adj[" << i << "] : ";
        for(unsigned j = 0; j < deg[i]; j++){
            cout << adj_vec[i][j] << " ";
        }
        cout << endl;
    }
}

void SpecialBigraph::print_adj(unsigned i){
    for(unsigned j = 0; j < deg[i]; j++){
        cout << adj_vec[i][j] << " ";
    }
    cout << endl;
}

void SpecialBigraph::print_two_hop_adj(){
    /*unsigned maxDeg = 0;
    
    for(unsigned i = 0; i < num_vertices; i++){
        maxDeg = maxDeg >= two_hop_adj_vec[i].size() ? maxDeg : two_hop_adj_vec[i].size();
        
        cout << "two_hop_adj[" << i << "] : ";
        for(unsigned j = 0; j < two_hop_adj_vec[i].size(); j++){
            cout << two_hop_adj_vec[i][j] << " ";
        }
        cout << endl;
    }
    cout << "max two hop degree : " << maxDeg << endl;*/
    
    unsigned maxDeg = 0;
    
    for(unsigned i = 0; i < n_vertices[0]; i++){
        maxDeg = maxDeg >= two_hop_adj_size[i] ? maxDeg : two_hop_adj_size[i];
        
        cout << "two_hop_adj[" << i << "] : ";
        for(unsigned j = 0; j < two_hop_adj_size[i]; j++){
            cout << two_hop_adj_vec[i][j] << " ";
        }
        cout << endl;
    }
    cout << "max two hop degree : " << maxDeg << endl;
}

void SpecialBigraph::print_edges(){
    cout << "#vertices : " << num_vertices <<endl;
    cout << "#edges : " << num_edges << endl;
    for(vector< pair<unsigned, unsigned> >::iterator it = list_of_edges.begin(); it != list_of_edges.end(); it++){
        cout << it->first << " " << it->second << endl;
    }
}

void SpecialBigraph::print_deg(){
    sort(deg, deg+num_vertices);
    for(unsigned i = num_vertices - 1; i >= num_vertices - 1000; i--){
        cout << deg[i] << endl;
    }
}

void SpecialBigraph::print_bclique(ostream &os, vector<unsigned> &left_vertices, vector<unsigned> &right_vertices){
    for(unsigned i = 0; i < left_vertices.size(); i++){
        #ifdef LARGE_BICLIQUES
        os << original_ids[left_vertices[i]] << " ";
        #else
        os << left_vertices[i] << " ";
        #endif
    }
    os << "| ";
    for(unsigned i = 0; i < right_vertices.size(); i++){
        #ifdef LARGE_BICLIQUES
        os << original_ids[right_vertices[i]] << " ";
        #else
        os << right_vertices[i] << " ";
        #endif
    }
    os << endl;
}

void SpecialBigraph::print_results(){
    #ifdef COUNT_ONLY
    cout << "Total # results : " << result_count << endl;
    #else
    #ifdef LARGE_BICLIQUES
    /*cout << "Total # results : " << large_bcliques.size() << endl;
    for(vector< pair<vector<unsigned>, vector<unsigned> > >::iterator it = large_bcliques.begin(); it != large_bcliques.end(); it++){
        print_bclique(it->first, it->second);
    }*/
    cout << "Total # results : " << large_bcliques_map.size() << endl;
    /*for(unordered_map<string, vector<unsigned> >::iterator it = large_bcliques_map.begin(); it != large_bcliques_map.end(); it++){
        vector<unsigned> right_vertices = Tools::toVector(it->first);
        print_bclique(it->second, right_vertices);
    }*/
    retrieve_edge_cover_result();
    #else
    cout << "Total # results : " << bcliques.size() << endl;
    /*for(vector< pair<vector<unsigned>, vector<unsigned> > >::iterator it = bcliques.begin(); it != bcliques.end(); it++){
        print_bclique(cout, it->first, it->second);
    }*/
    #endif
    #endif
}
    
string SpecialBigraph::make_outfile_name(string dataname, unsigned pv, unsigned qv, unsigned clique_num, unsigned edge_num){
    string ans = "";
    
    std::size_t found = dataname.find_last_of("/");
    ans += dataname.substr(0, found) + "/result/" + dataname.substr(found + 1) + "_" + to_string(pv) + "_" + to_string(qv) + "_" + to_string(clique_num) + "_" + to_string(edge_num) + ".txt";
    return ans;
}
    
void SpecialBigraph::retrieve_edge_cover_result(){
    large_bcliques.resize(large_bcliques_map.size());
    unsigned i = 0;
    for(unordered_map<string, vector<unsigned> >::iterator it = large_bcliques_map.begin(); it != large_bcliques_map.end(); it++){
        vector<unsigned> right_vertices = Tools::toVector(it->first);
        LargeBiclique largeBiclique(it->second, right_vertices);
        large_bcliques[i++] = largeBiclique;
    }
    vector<vector<bool> > adj_matrix(n_vertices[0],vector<bool>(n_vertices[1]));
    for(i = 0; i < n_vertices[0]; i++){
        for(unsigned j = 0; j < n_vertices[1]; j++){
            adj_matrix[i][j] = false;
        }
    }
    sort(large_bcliques.begin(), large_bcliques.end());
    for(i = 0; i < large_bcliques.size(); i++){
        LargeBiclique lb = large_bcliques[i];
        bool skip = false;
        for(unsigned j = 0; j < lb.left_vertices.size(); j++){
            for(unsigned k = 0; k < lb.right_vertices.size(); k++){
                if(adj_matrix[lb.left_vertices[j]][lb.right_vertices[k] - n_vertices[0]]){
                    skip = true;
                    break;
                }
            }
            if(skip){
                break;
            }
        }
        if(!skip){
            for(unsigned j = 0; j < lb.left_vertices.size(); j++){
                for(unsigned k = 0; k < lb.right_vertices.size(); k++){
                    adj_matrix[lb.left_vertices[j]][lb.right_vertices[k] - n_vertices[0]] = true;
                }
            }
            max_edge_cover_bcliques.emplace_back(lb);
        }
    }
    cout << "max_edge_cover_result" << endl;
    cout << "#large bicliques : " << max_edge_cover_bcliques.size() << endl;
    lint covered_edges = 0;
    for(vector<LargeBiclique>::iterator it = max_edge_cover_bcliques.begin(); it != max_edge_cover_bcliques.end(); it++){
        covered_edges += it->left_vertices.size() * it->right_vertices.size();
    }
    cout << "#covered edges : " << covered_edges << endl;
    
    string dataname = data_file_path.substr(0, data_file_path.rfind("."));
    cout << "dataname : " << dataname << endl;
    string out_file_path = make_outfile_name(dataname, p, q, max_edge_cover_bcliques.size(), covered_edges);
    cout << out_file_path << endl;
    ofstream fout;
    fout.open(out_file_path);
    for(vector<LargeBiclique>::iterator it = max_edge_cover_bcliques.begin(); it != max_edge_cover_bcliques.end(); it++){
        print_bclique(fout, it->left_vertices, it->right_vertices);
    }
    fout.close();
}
    
void SpecialBigraph::print_map(unordered_map<unsigned, unsigned> ids){
    cout << "new mapping is as follows" << endl;
    for(unordered_map<unsigned, unsigned>::iterator it = ids.begin(); it != ids.end(); it++){
        cout << it->first << ", " << it->second << endl;
    }
}
    

int main(int argc, char *argv[]){
    double beg_clock, end_clock, elapsed_time;
    
    printf( "argc=%d\n", argc );
    
    SpecialBigraph *sbgraph;
    if(argc < 5){
        cout << "Too few arguments" << endl;
        return 0;
    }
    else if(argc == 5){
        for( int i = 0; i < argc; ++i )
            printf( "argv[%d]=%s\n", i, argv[i] );
        sbgraph = new SpecialBigraph(argv[1], atoi(argv[2]), atoi(argv[3]), atoi(argv[4]));
    }
    else{
        for( int i = 0; i < argc; ++i )
            printf( "argv[%d]=%s\n", i, argv[i] );
        sbgraph = new SpecialBigraph(argv[1], atoi(argv[2]), atoi(argv[3]), atoi(argv[4]), atoi(argv[5]));
    }
    
    beg_clock = clock();
    sbgraph->read_graph();
    end_clock = clock();
    elapsed_time = (end_clock - beg_clock) / CLOCKS_PER_SEC;
    cout << "Read graph: using " << elapsed_time << " seconds." << endl;
    
    beg_clock = clock();
    #ifdef COUNT_ONLY
    if(atoi(argv[2]) == 2 && atoi(argv[3]) == 2){ //counting butterflies
        sbgraph->count_butterflies();
        end_clock = clock();
        elapsed_time = (end_clock - beg_clock) / CLOCKS_PER_SEC;
        cout << "Count butterflies: using " << elapsed_time << " seconds." << endl;
        sbgraph->print_results();
        return 0;
    }
    else if(!sbgraph->prepare_graph())
        return 0;
    #else
    if(!sbgraph->prepare_graph())
        return 0;
    #endif
    end_clock = clock();
    elapsed_time = (end_clock - beg_clock) / CLOCKS_PER_SEC;
    cout << "Construct graph: using " << elapsed_time << " seconds." << endl;
    
    //return 0;
    
    beg_clock = clock();
    sbgraph->listing_cliques();
    end_clock = clock();
    elapsed_time = (end_clock - beg_clock) / CLOCKS_PER_SEC;
    cout << "Computing biclique: using " << elapsed_time << " seconds." << endl;
    
    //cout << "Cost in finding adjs : " << time_counter1 << " seconds." << endl;
    sbgraph->print_results();

    cout << "Memory usage : " << sbgraph->getMemoryUse() / (1024.0 * 1024.0) << "MB" << endl;
    
    delete sbgraph;
    
    return 0;
}
