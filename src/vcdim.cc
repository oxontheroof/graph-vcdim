#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <fstream>
// #include <iterator>
// #include <memory>
#include <iostream>
#include <ostream>
#include <utility>
#include <algorithm>
// #include <queue>
#include <limits>
#include <vector>

#include "graph.hh"
#include "integers.hh"
#include "vcdim.hh"
#include "distrib.hh"
#include "md/Graph.hpp"
#include "md/MDTree.hpp"


vcdim::vcdim(const graph & gr, uint known_lb, uint vcdim_target)
        : g(gr),
          mapping_to_orig(gr.nb_nodes(), node(-1)),
          part(gr.nb_nodes()),
          shat_set(),
          empty_shat_set(gr.nb_nodes()),
          ball_size(gr.nb_nodes()),
          local_ub(gr.nb_nodes(), log_2(gr.nb_nodes())),
          local_ub_inter(),
          local_ub_cont(gr.nb_nodes(), log_2(gr.nb_nodes())),
          local_lb(gr.nb_nodes(), 0),
          x_ball(gr.nb_nodes()),
          deg_ub_count(8*sizeof(mask), 0),
          nodes(),
          rank(gr.nb_nodes(), gr.nb_nodes()),
          in_nodes(gr.nb_nodes(), false),
          node_mask(gr.nb_nodes(), 0),
          lower_bound(known_lb),
          upper_bound(vcdim_ub_on_high_degrees(gr)),
          nb_visits(g.nb_nodes(), 0),
          nb_shattered(0),
          nb_visits_total(0),
          highest_target_g(gr.nb_nodes(), 0),
          highest_target_h(gr.nb_nodes(), 0)
{
    for (node u : g.nodes()) { mapping_to_orig[u] = u; } // identity
    shat_set.reserve(8*sizeof(mask));
    local_ub_inter.add_set(g.nb_nodes() - 1);
    nodes.reserve(g.nb_nodes());
    init_ub_cont();
}

// we compute the following upper bound : g must have t vertices with degree >= 2**(t - 1) - 1
uint vcdim_ub_on_high_degrees(const graph g) {
    std::vector<uint> deg(g.nb_nodes());
    uint max_deg = 0;
    for (node u : g.nodes()) {
        uint d = g.degree(u);
        if (d > max_deg) { max_deg = d; }
        deg[u] = d;
    }

    std::sort(deg.begin(), deg.end());

    if (g.nb_nodes() <= 2) {
        return 1;
    }

    uint s = 1;  // size of a shattered set
    uint min_deg_s = 0;  // min value for the s highest degrees = 2**s - 1
    while (min_deg_s <= deg[g.nb_nodes() - s]) {
        min_deg_s = 2 * min_deg_s + 1;
        ++s;
    }
    return s - 1;  // at this point, it was checked that s was not possible (but s - 1 was)
}


void vcdim::init_ub_cont() {  // inits local_ub_cont with the degree bound
    local_ub_cont.resize(g.nb_nodes());  /// happens when kcore_ubs=true

    for (node u : g.nodes()) {
        // upper bound on any shattered set containing u:
        if (g.neighbors(u).size() > 0) {
            local_ub_cont[u] = 1 + log_2(g.degree(u) + 1);
        } else {
            local_ub_cont[u] = 0; // deactivated nodes with reverse
        }
    }
    //used in local_bounds
    std::cerr << "bounds :  lb=" << lower_bound << " ub=" << upper_bound << "\n";
    std::cerr <<"  local_ub_cont: ";
    distrib(g.nb_nodes(),
            [this](size_t i) { return local_ub_cont[i]; }).print(std::cerr);
    
}



uint vcdim::greedy_vcdim_lb(const uint maxvisits) {
    nodes.clear();
    for (node u : g.nodes()) {
        nodes.push_back(u);
        nb_visits[u] = 0;
    }
    // order nodes by decr deg
     std::sort(nodes.begin(), nodes.end(),
              [this](const node u, const node v) {
                   return g.degree(u) > g.degree(v);
               });
     for (uint xi = 0; xi < nodes.size(); ++xi) {
         compute_shattered_greedy(maxvisits, xi, empty_shat_set, 0);
     }
     std::cerr << "maxvisits=" << maxvisits
               <<" gives lb="<< lower_bound <<"\n";
     return lower_bound;
}

uint vcdim::compute_shattered_greedy(const uint maxvisits,
                                        uint xi,
                                        const shat_set_table & sh_par,
                                        uint size){
    node x = nodes[xi];
    if (nb_visits[x] >= maxvisits) return lower_bound; // too many visits
    ++(nb_visits[x]);
    if (local_ub_cont[x] <= lower_bound) return lower_bound;
    
    if (g.degree(x) + 1 < sh_par.table.size()) return lower_bound; // not shat
    
    
    shat_set_table sh(sh_par);
    std::vector<uint> & table = sh.table;
    assert(size + 1 < 8*sizeof(mask)); // mask overflow, vcdim is too high
    mask mask_x = mask(1) << size;
    bool continue_growing = true;
    uint min_size_part = 1 << (lower_bound + 1 - size - 1); // minimum size of parts to allow to grow to a shattered set of size lower_bound+1 or more
    for (node u : g.neighbors(x)) {
        mask y_u = node_mask[u]; // trace of u on parent shat set (without x)
        assert(table[y_u] > 0);
        table[y_u] -= 1; // was counted before adding x
        if (table[y_u] < min_size_part) {
            return lower_bound; // cannot grow > lower_bound
        } else if (table[y_u] <= 1) {
            continue_growing = false; // cannot split into two classes
        }
        y_u ^= mask_x;      // trace with x
        table[y_u] += 1; // one more neighbor with trace y_u
    }
    for (mask y = mask_x; y < (mask_x << 1); ++y) {
        if (table[y] < min_size_part) {
            return lower_bound; // cannot grow > lower_bound
        } else if (table[y] <= 1) {
            continue_growing = false; // cannot split into two classes
        }
    }
    shat_set.push_back(x);
    ++size;
    if (update_lower_bound(size)) {
        std::cerr << shat_set <<" is shattered\n";
    }
    uint max_shat = size;
    if (continue_growing) {
        for (node y : g.neighbors(x)) node_mask[y] ^= mask_x; // update traces
        for (uint yi = xi+1;
             yi < xi + std::max(uint(4),maxvisits/2) // try only following high deg nodes
                 && yi < nodes.size();
             ++yi) {
            max_shat = compute_shattered_greedy(maxvisits, yi, sh, size);
        }
        for (node y : g.neighbors(x)) node_mask[y] ^= mask_x; // restore traces
    }
    shat_set.pop_back();
    return max_shat;
}


uint vcdim::compute_vcdim(ordering ord,
                          bool kcore_ubs,
                          bool local_ubs,
                          bool reduce,
                          bool sparse,
                          bool ball2,
                          uint maxvisits,
                          bool just_overhead
                          ) {

    std::cerr <<"Params: ordering="<< ord
              <<" kcore_ubs="<< kcore_ubs
              <<" local_ubs="<< local_ubs
              <<" reduce="<< reduce
              <<" sparse="<< sparse
              <<" ball2="<< ball2
              <<" maxvisits="<< maxvisits
              <<"\n";

    // ------- Get pretty good lower_bound ---
    
    greedy_vcdim_lb(maxvisits);
    
    
    // ----- Reduce graph to high deg. nodes while preserving traces ------

    graph original_g(g);

    if (reduce) {
        uint redub = reduce_graph();  // only does one step -- for lower_bound + 1
        if (redub <= lower_bound) return lower_bound;
        
        // we re-build the graph in the same fashion than reverse
        graph g_empty;  // preparation of g
        g_empty.add_set(original_g.nb_nodes() - 1);
        g_empty.add_elt(original_g.nb_nodes() - 1);

        g = g_empty;  // we init before the loop to an empty graph
        
        uint nb_nodes = 0;

        for (node u : original_g.nodes()) {  // (this loop could be made linear)
            if (highest_target_h[u] > lower_bound) {
                ++nb_nodes;
                // small correction : distinguish just added nodes and already used nodes
                for (node v : original_g.neighbors(u)) {
                        if (highest_target_g[v] > lower_bound) g.add(u, v);
                    }
                if (g.neighbors(u).size() > 0) {
                    local_ub_cont[u] = 1 + log_2(g.degree(u) + 1);  // don't forget + 1 here
                    assert(local_ub_cont[u] > lower_bound);
                } else {  // for deactivated nodes in this algorithm
                    g.add(u, u);
                    local_ub_cont[u] = 0;
                }
            }
            mapping_to_orig[u] = u; 
        }
        std::cerr << "nb_nodes=" << nb_nodes << std::endl;
    }
    
    // --------- Only high deg nodes can be part of a large shattered set ---

    nodes.clear();
    std::vector<uint> high_deg_ubs;
    for (node u : g.nodes()) {
        if (local_ub_cont[u] > lower_bound) {
            nodes.push_back(u);
            in_nodes[u] = true;
            high_deg_ubs.push_back(local_ub_cont[u]);
        }
    }  /// n'a pas la bonne taille ici

    std::cerr <<"  local_ub_cont high deg only: ";
    distrib(high_deg_ubs).print(std::cerr);
    std::cerr << nodes.size() <<" nodes with degree >= 2^lb-1 = "
              << ((1 << lower_bound) - 1) <<"\n";

    if (nodes.size() == 0 || lower_bound >= upper_bound) return lower_bound;
    

    // ----------------- Choose ordering for high deg. nodes --------------

    std::vector<uint> kcore_rank;

    if (ord == ord_kcore) {
    
        std::vector<uint> prerank(g.nb_nodes());
        for (node u : g.nodes()) {
            if (local_ub_cont[u] > lower_bound) {
                prerank[u] = 1;
            } else {
                prerank[u] = 0;
            }
        }
    
        kcore_rank = g.kcore_ranking(prerank);
    
        std::sort(nodes.begin(), nodes.end(),
                [&kcore_rank](const node u, const node v) {
                    return kcore_rank[u] < kcore_rank[v];
                });

    } else if (ord == ord_degree) {

        std::sort(nodes.begin(), nodes.end(),
                [this](const node u, const node v) {
                    return g.degree(u) < g.degree(v);
                });

    } else if (ord == ord_degree_dec) {

        std::sort(nodes.begin(), nodes.end(),
                [this](const node u, const node v) {
                    return g.degree(u) > g.degree(v);
                });

    } else if (ord == ord_locub) {

        compute_local_upper_bounds();
        std::sort(nodes.begin(), nodes.end(),
                [this](const node u, const node v) {
                    return local_ub[u] < local_ub[v];
                });
        
    } else if (ord == ord_random) {

        //std::srand(1234); // for reprocudibility
        std::srand(std::time(nullptr)); // for variability
        for (uint i = nodes.size(); i > 1; --i) {
            uint j = std::rand() % i;
            std::swap(nodes[i-1], nodes[j]);
        }
        
    } else {
        // this was a bad idea
        // std::sort(nodes.begin(), nodes.end());
    }
    // else, no ordering 

    
    // ------------ rank high deg nodes according to ordering ---------------
    
    for (uint i = 0; i < nodes.size(); ++i) { rank[nodes[i]] = i;}

    
    // -------------- better ub_cont through kcore elim + bound -------------

    std::vector<uint> & kcore_ub_cont = local_ub_cont;
        
    if (kcore_ubs) {

        if (kcore_rank.size() == 0) {
            kcore_rank = g.kcore_ranking();
        }
    
        std::vector<uint> rank_all(g.nb_nodes());
        // high deg nodes after:
        for (node u : g.nodes()) {
            if (in_nodes[u]) rank_all[u] = g.nb_nodes() + rank[u];
            else rank_all[u] = kcore_rank[u];
        }
        kcore_ub_cont = kcore_elim_ub(rank_all);
        
    } 

    assert(kcore_ub_cont.size() >= g.nb_nodes());
    
    
    // --- Use local upper bounds (on shat. set included in N[u] for all u) ---

    uint nb_loc_max = 0;
        
    if (local_ubs) {
        compute_local_upper_bounds(1);
        nb_loc_max = update_upper_bound();  
        // retourne le nb de nodes qui ont une local_ub[_???] maximale
    }


    // -- Sparse version of main loop: to obtain tight local ub on many nodes --

    if (sparse) {
        sparse_ub_cont(std::max(lower_bound - 1,uint(3)), ball2);
    }


    // -- Just measure overhead. --

    if (just_overhead) {
        return 0;
    }

    
    // ---- Main loop: scan all shattered subsets of high deg nodes --------


    std::vector<uint> ball_seen(g.nb_nodes(), false);

    nb_shattered = 0;
    nb_visits_total = 0;
    double bsize_sum = 0.;
    double deg_sum = 0.;
    uint root_nb = 0;
    

    for (uint xi = 0; xi < nodes.size(); ++xi) { 
        node x = nodes[xi]; // Search shattered sets S containing x and nodes after x:
        assert(rank[x] == xi);
        progress(xi, nodes.size(),1);

        local_ub_cont[x] = std::min(local_ub_cont[x],
                                    std::max(lower_bound, kcore_ub_cont[x]));
        
        if (local_ub_cont[x] > lower_bound) {

            root_nb += 1;

            if (ball2) {
                // Compute B(x,2) \cap { remaining high deg nodes }:
                x_ball.clear();
                for (node v : g.neighbors(x)) {

                    if (g.degree(v) + 1 <= lower_bound) continue; 
                    // if a shat. set of size > lower_bound contains x and y,
                    // some node v must be neighbor of all shat. set and thus has deg+1 > lower_bound
                    deg_sum += 1.;
                    for (node y : g.neighbors(v)) {
                        if ( ( ! ball_seen[y] ) // already added
                            && rank[y] >= xi // y comes after x in the ordering
                            && local_ub_cont[y] > lower_bound // we look for a shatttered set greater than lower_bound
                            ) {
                            x_ball.push_back(y);
                            ball_seen[y] = true;
                        }
                    }
                }
                for (node y : x_ball) { ball_seen[y] = false; }
                std::sort(x_ball.begin(), x_ball.end(),
                        [this](const node u, const node v) {
                            return rank[u] < rank[v];
                        });
                assert(x_ball.front() == x);

                bsize_sum += double(x_ball.size());

                compute_shattered_with(local_ub_cont[x],
                                    x_ball.begin(), x_ball.end(),
                                    empty_shat_set, 0);

            } else {

                compute_shattered_with(local_ub_cont[x],
                                    nodes.begin() + xi, nodes.end(),
                                    empty_shat_set, 0);

            }
        }
            
        if (lower_bound >= upper_bound) break;

        if (local_ubs) { // update local upper bounds when excluding x:
            for(node y : g.neighbors(x)) {
                local_ub_inter[y].pop_back();  // retire la dernière des ub sur des sh. sets dans {y, ...} --- est-ce bien y ?
                uint ub = local_ub_inter[y].back();  // l' 'avant-dernier' élément de cet ensemble, donc
                if (ub < local_ub[y]) {
                    if (local_ub[y] >= upper_bound) {
                        assert(nb_loc_max > 0);
                        --nb_loc_max;
                    }
                    local_ub[y] = ub;   // LE BUT = ICI : la ub de y est mise à jour pour la suite
                }
            }

            if (nb_loc_max == 0) {      // on aurait retiré toutes les local_ub maximales
                nb_loc_max = update_upper_bound();
                if (lower_bound >= upper_bound) break;
            }
                // NB : est-ce qu'on ne peut pas améliorer cette étape avec un tas ?

        }
        
    }

    std::cerr <<"nb_shattered="<< nb_shattered <<"\n";
    std::cerr <<"nb_visits_total="<< nb_visits_total <<"\n";
    std::cerr <<"nb_root_balls="<< root_nb <<"\n";
    std::cerr <<"avg_degree="<< deg_sum / double(root_nb) <<"\n";
    std::cerr <<"avg_ball_size="<< bsize_sum / double(root_nb) <<"\n";
    std::cerr <<"ball_size sum=" << bsize_sum << "\n";

    return lower_bound;
}


bool is_shattered(std::vector<node> set, graph gr) {
    uint s = set.size();
    std::vector<uint> table(1 << s, 0);

    for (node u : gr.nodes()) {
        // compute N[U] n set
        uint trace = 0;
        uint i = 0;
        for (node n : set) {
            for (node v : gr.neighbors(u)) {
                if (v == n) {
                    trace += (1 << i);
                    // break;
                }
            }
            ++i;
        }
        ++table[trace];
    }

    for (uint t : table) {
        if (t == 0) return false;
    }
    return true;
}

bool belongsto(node x, std::vector<node> v) {
    for (node y : v) {
        if (x == y) {
            return true;
        }
    }
    return false;
}

// compute the VC-dim by updating from upper-bound
uint vcdim::compute_vcdim_reverse(ordering ord,
                          bool kcore_ubs,
                          bool local_ubs,
                          bool reduce,
                          bool sparse,
                          bool ball2,
                          uint maxvisits,
                          bool just_overhead
                          ) {

    std::cerr << "\n ============ compute_vcdim in REVERSE ORDER ============ \n"; 

    std::cerr <<"Params: ordering="<< ord
              <<" kcore_ubs="<< kcore_ubs
              <<" local_ubs="<< local_ubs
              <<" reduce="<< reduce
              <<" sparse="<< sparse
              <<" ball2="<< ball2
              <<" maxvisits="<< maxvisits
              <<"\n";


                /*  
                *   The base is a loop with decreasing upper-bound; it launches 
                *
                *       * first, a pre-processing of the graph with the current upper-bound
                *       * then, if the graph is still not discarded, DFS where we *stop* if we find the current upper-bound 
                *       * at the end, if we found upper-bound - 1, this is also the result, we can update and return upper-bound 
                *       * else : go to next iteration (decrease upper-bound ...)
                *
                */

    // ----------- Get first upper-bound ---------- //

    greedy_vcdim_lb();


    // --------- Reduce the graph at a maximum and build all intermediary G / H ------ //

    graph original_g(g);
    uint reduction_ub = reduce_graph(upper_bound);
    upper_bound = std::min(reduction_ub, upper_bound);
    /// g.export_to_file("reduced_vcdim-reverse.txt");
    

    // ------- Sorting the graph's neighbourhoods = rebuilding the graph from scratch ----- //

    // Sorting neighbourhoods 
    graph new_g;
    new_g.add_set(original_g.nb_nodes() - 1);
    
    // a vector of indices for each neighbourhood
    // property : target b = [ neigh_tb[b + 1], neigh_tb[b] [
    std::vector<std::vector<uint>> neighbourhoods_target_bounds_g(
        original_g.nb_nodes(), 
        std::vector<uint>(upper_bound + 2, 0));
    

    // a vector of nodes for each bound level 
    std::vector<std::vector<node>> nodes_by_rank(
        upper_bound + 1, 
        std::vector<node>(0));

    for (uint b = 0; b < upper_bound + 1; ++b ) nodes_by_rank[b].reserve(original_g.nb_nodes());


    for (node u : original_g.nodes()) {
        for (node v : original_g.neighbors(u)) {
            nodes_by_rank[highest_target_g[v]].push_back(v);
        }
        for (int b = upper_bound; b >= 0; --b) {
            for (node v : nodes_by_rank[b]) {
                new_g.add(u, v);  // this should add vertices in the corresponding order
            }
            nodes_by_rank[b].clear();
            neighbourhoods_target_bounds_g[u][b] = new_g.neighbors(u).size();
        }        
    }

    assert(original_g.nb_nodes() == new_g.nb_nodes());
    assert(original_g.nb_edges() == new_g.nb_edges());

    for (node i : new_g.nodes()) mapping_to_orig[i] = i;


    // Sort nodes : use nodes_by_rank again, same technique
    // property : highest_h b = interval [ntb[b + 1], ntb[b][
    // |highest_h >= b| = ntb[b]
    std::vector<uint> nodes_target_bounds_h(upper_bound + 2, 0);
    
    for (node u : new_g.nodes()) {
        nodes_by_rank[highest_target_h[u]].push_back(u);
    }
    
    nodes.clear();

    for (int b = upper_bound; b >= 0; --b) {
        for (node u : nodes_by_rank[b]) {
            nodes.push_back(u);
            in_nodes[u] = true;
        }
        nodes_target_bounds_h[b] = nodes.size();
    }

    nodes_target_bounds_h[upper_bound + 1] = 0;
    assert(nodes.size() == new_g.nb_nodes());  // all nodes of g were included in 'nodes'


    /// vérifier autour d'ici, 0 est mal casé parmi les nodes


    /// some asserts on the previous work
    for (uint b = 0; b <= upper_bound; ++b) {
        for (uint s = nodes_target_bounds_h[b + 1]; s < nodes_target_bounds_h[b]; ++s) {
            
            node u = nodes[s];
            uint min_deg = (1 << (b - 1));

            assert(highest_target_h[u] == b);
            assert(highest_target_g[u] >= highest_target_h[u]);
            assert(new_g.degree(u) + 1 >= min_deg);

            uint first_neighbour_geb = 0; // neighbourhoods_target_bounds[u][b + 1];
            uint nb_neighbour_geb = neighbourhoods_target_bounds_g[u][b] - first_neighbour_geb;
            uint nb_neighbour_geb2 = 0; // other way to check
            for (node v: new_g.neighbors(u)) {
                if (highest_target_g[v] >= b) ++nb_neighbour_geb2;
            }
            
            assert(nb_neighbour_geb == nb_neighbour_geb2);
            assert(nb_neighbour_geb >= min_deg);
            assert(nb_neighbour_geb2 >= min_deg);

            // here : we can do all init_ub_cont
            local_ub_cont[u] = b;
        }
    }


    // ==============================================
    // graph reductions and nodes are now well built
    // ==============================================

    // -----------  Sorting high-deg nodes ----------- //
    // we will sort 'nodes' by slices of equal ub
    /// TODO add MD option

    std::vector<uint> kcore_rank;

    if (ord == ord_kcore) {
    
        std::vector<uint> prerank(g.nb_nodes());
        for (node u : g.nodes()) {
            if (local_ub_cont[u] > lower_bound) {
                prerank[u] = 1;
            } else {
                prerank[u] = 0;
            }
        }
    
        kcore_rank = g.kcore_ranking(prerank);
    
        std::sort(nodes.begin(), nodes.end(),
                [&kcore_rank](const node u, const node v) {
                    return kcore_rank[u] < kcore_rank[v];
                });

    } else if (ord == ord_degree) {

        std::sort(nodes.begin(), nodes.end(),
                [this](const node u, const node v) {
                    return g.degree(u) < g.degree(v);
                });

    } else if (ord == ord_degree_dec) {

        std::sort(nodes.begin(), nodes.end(),
                [this](const node u, const node v) {
                    return g.degree(u) > g.degree(v);
                });

    } else if (ord == ord_locub) {

        compute_local_upper_bounds();
        std::sort(nodes.begin(), nodes.end(),
                [this](const node u, const node v) {
                    return local_ub[u] < local_ub[v];
                });
        
    } else if (ord == ord_random) {

        //std::srand(1234); // for reprocudibility
        std::srand(std::time(nullptr)); // for variability
        for (uint i = nodes.size(); i > 1; --i) {
            uint j = std::rand() % i;
            std::swap(nodes[i-1], nodes[j]);
        }
        
    } else {
        // this was a bad idea
        // std::sort(nodes.begin(), nodes.end());  // order of entry
    }


    std::vector<uint> & kcore_ub_cont = local_ub_cont;
    
    // this actually does not work
    if (kcore_ubs) {

        if (kcore_rank.size() == 0) {
            kcore_rank = g.kcore_ranking();
        }
    
        std::vector<uint> rank_all(g.nb_nodes());
        // high deg nodes after:
        for (node u : g.nodes()) {
            if (in_nodes[u]) rank_all[u] = g.nb_nodes() + rank[u];
            else rank_all[u] = kcore_rank[u];
        }
        kcore_ub_cont = kcore_elim_ub(rank_all);
        
    } 


    for (uint i = 0; i < nodes.size(); ++i) { rank[nodes[i]] = i; }


    // ---------  Some stats about g  ---------- //

    std::cerr << " --- About original g : ";
    new_g.stats();

    std::cerr << "Converting to mdgraph ...\n";
    ds::graph::Graph dsg = new_g.mdgraph_convert();
    std::cerr << "Computing mod-decomp ...\n";
    modular::MDTree mdt = modular::modular_decomposition(dsg);
    std::cerr << "The original graph has modular-width = " << mdt.modular_width() << std::endl;

    if (reduce) {
        // we init before the loop to an empty graph; we update g at each step by adding missing vertices
        graph g_empty;  // preparation of g
        g_empty.add_set(new_g.nb_nodes() - 1);
        g_empty.add_elt(new_g.nb_nodes() - 1);
        g = g_empty;  
    }

    while (upper_bound > lower_bound) {
        
        for (node u : new_g.nodes()) {  // (this loop could be made linear)
            if (highest_target_g[u] >= upper_bound) {
                // small correction : distinguish just added nodes and already used nodes
                for (uint vi = (highest_target_g[u] > upper_bound ? neighbourhoods_target_bounds_g[u][upper_bound + 1] : 0);
                    vi < neighbourhoods_target_bounds_g[u][upper_bound]; ++vi) {
                        node v = new_g.neighbors(u)[vi];
                        g.add(u, v);
                }
            } 
        }
        
        
        std::cerr << " --- Some stats about g : \n";
        /// g.stats();  
        /// fails in the first iteration, with empty sets

        std::cerr << "Converting to mdgraph ...\n";
        ds::graph::Graph dsg = g.mdgraph_convert();
        std::cerr << "Computing mod-decomp ...\n";
        modular::MDTree mdt = modular::modular_decomposition(dsg);
        std::cerr << "The current graph has modular-width = " << mdt.modular_width() << std::endl;

        /// This now does not fail
        // uint min_deg = (1 << (upper_bound - 1)) - 1;
        // for (uint ui = 0; ui < nodes_target_bounds_h[upper_bound]; ++ui) {
        //     node u = nodes[ui];
        //     uint nb_neigh_ge_ub = 0;
        //     for (node v : new_g.neighbors(u)) {
        //         if (highest_target_g[v] >= upper_bound) ++ nb_neigh_ge_ub;
        //     }
        //     assert(nb_neigh_ge_ub >= min_deg);  /// this doesn't fail
        //     assert(g.degree(u) >= min_deg);  /// this fails
        // }

        // ------- Get local_ub_cont, upper_bound and pretty good lower_bound ---

        /// now already done
        /// init_ub_cont();  // reveals a problem


        // =====================================================================
        // -------------- better ub_cont through kcore elim + bound -------------

        std::vector<uint> kcore_rank;
        std::vector<uint> & kcore_ub_cont = local_ub_cont;
            
        if (kcore_ubs) {
            if (kcore_rank.size() == 0) {
                kcore_rank = g.kcore_ranking();
            }
            std::vector<uint> rank_all(g.nb_nodes());
            // high deg nodes after:
            for (node u : g.nodes()) {
                if (in_nodes[u]) rank_all[u] = g.nb_nodes() + rank[u];
                else rank_all[u] = kcore_rank[u];
            }
            kcore_ub_cont = kcore_elim_ub(rank_all);
            /// HERE, kcore_ub_cont takes the size of the current g, and it modifies local_ub_cont
        }

        assert(kcore_ub_cont.size() >= g.nb_nodes());

        // =======================================================================
        // --- Use local upper bounds (on shat. set included in N[u] for all u) ---
        /// --> SAME THING


        uint nb_loc_max = 0;
        if (local_ubs) {
            compute_local_upper_bounds(1);
            nb_loc_max = update_upper_bound();  
        }

        // =======================================================================
        // -- Sparse version of main loop: to obtain tight local ub on many nodes --
        /// --> Defaulted to 0

        if (sparse) {
            sparse_ub_cont(std::max(lower_bound - 1,uint(3)), ball2);
        }


        // ===========================================
        // -- Just measure overhead. --
        
        if (just_overhead) {
            --upper_bound;  // we will go to the end of the loop
            continue;
        }

        // ---- Main loop: scan all shattered subsets of high deg nodes --------

        // =======================================================
        // --> change for good number of nodes, or move before
        std::vector<uint> ball_seen(g.nb_nodes(), false);
        nb_shattered = 0;
        nb_visits_total = 0;
        double bsize_sum = 0.;
        double deg_sum = 0.;
        uint root_nb = 0;
        

        // the bounds for the first element of a shattered set
        uint first_candidate_begin = 0;
        uint first_candidate_end = nodes_target_bounds_h[upper_bound];
        uint loop_size = first_candidate_end - first_candidate_begin;

        std::cerr << "loop size : " << loop_size << "; lb=" << lower_bound << ", ub=" << upper_bound << std::endl;
        std::cerr << "  (interval is " << first_candidate_begin << " to " << first_candidate_end << ")\n";

        for (uint xi = first_candidate_begin; xi < first_candidate_end; ++xi) {

            node x = nodes[xi]; // Search shattered sets S containing x and nodes after x:
            assert(rank[x] == xi);
            progress(xi - first_candidate_begin, loop_size,1);

            // kcore_ub_cont may evolve
            // local_ub_cont[x] = std::min(local_ub_cont[x],
            //                             std::max(lower_bound, kcore_ub_cont[x]));

            assert (local_ub_cont[x] >= upper_bound);
            //// in reverse version

            if (local_ub_cont[x] >= upper_bound) {  // only nodes where we can expect upper_bound

                root_nb += 1;

                if (ball2) { // Compute B(x,2) \cap { remaining high deg nodes }:
                    x_ball.clear();
                    for (node v : g.neighbors(x)) {

                        if (g.degree(v) + 1 < upper_bound) continue; 
                        // if a shat. set of size >= upper_bound contains x and y, some node v 
                        // must be neighbour of all shat. set and thus has deg+1 >= upper_bound
                        /// NOTE : we could put a stronger condition (degen(v) + 1 < target)
                        
                        deg_sum += 1.;
                        
                        for (node y : g.neighbors(v)) {
                            if ( ( ! ball_seen[y] ) // already added
                                && rank[y] >= xi // y comes after x in the ordering
                                && local_ub_cont[y] >= upper_bound // we look for a shatttered set of size >= upper_bound
                                
                                // //// unnecessary
                                // && highest_target_h[y] >= upper_bound
                                // && g.degree(y) >= (1 << (upper_bound - 1)) - 1
                            ) {
                                x_ball.push_back(y);
                                ball_seen[y] = true;
                            }
                        }
                    }

                    for (node y : x_ball) { ball_seen[y] = false; }
                    std::sort(x_ball.begin(), x_ball.end(),
                            [this](const node u, const node v) {
                                return rank[u] < rank[v];
                            });
                    assert(x_ball.front() == x);

                    bsize_sum += double(x_ball.size());

                    compute_shattered_with(local_ub_cont[x],
                                        x_ball.begin(), x_ball.end(),
                                        empty_shat_set, 0, true);
                } else {

                    compute_shattered_with(local_ub_cont[x],
                                        nodes.begin() + xi, nodes.end(),
                                        empty_shat_set, 0, true);
                }
            }
            
            if (lower_bound >= upper_bound) return lower_bound;

            // 0-defaulted 
            if (local_ubs) { // update local upper bounds when excluding x:
                for(node y : g.neighbors(x)) {
                    local_ub_inter[y].pop_back();  // retire la dernière des ub sur des sh. sets dans {y, ...} --- est-ce bien y ?
                    uint ub = local_ub_inter[y].back();  // l' 'avant-dernier' élément de cet ensemble, donc
                    if (ub < local_ub[y]) {
                        if (local_ub[y] >= upper_bound) {
                            assert(nb_loc_max > 0);
                            --nb_loc_max;
                        }
                        local_ub[y] = ub;   // LE BUT = ICI : la ub de y est mise à jour pour la suite
                    }
                }

                if (nb_loc_max == 0) {      // on aurait retiré toutes les local_ub maximales
                    nb_loc_max = update_upper_bound();
                    if (lower_bound >= upper_bound) break;
                }
                    // NB : est-ce qu'on ne peut pas améliorer cette étape avec un tas ?
            }
        
        }

        assert(root_nb == (first_candidate_end - first_candidate_begin));

        std::cerr <<"nb_shattered="<< nb_shattered <<"\n";
        std::cerr <<"nb_visits_total="<< nb_visits_total <<"\n";
        std::cerr <<"nb_root_balls="<< root_nb <<"\n";
        std::cerr <<"avg_degree="<< deg_sum / double(root_nb) <<"\n";
        std::cerr <<"avg_ball_size="<< bsize_sum / double(root_nb) <<"\n";
        std::cerr <<"ball_size sum=" << bsize_sum << "\n";
        --upper_bound;
    }
    if (just_overhead) {
        std::cerr << "Did all loop with reduction only\n";
        return 0;
    }

    // lower_bound is always the size of the greatest shattered set found
    return lower_bound; 
}


void write_calls(std::string filename, uint nb, uint msp, uint locub, size_t lmxs, std::vector<node> shat_set) {
    std::ofstream file(filename, std::fstream::app);
    file << shat_set << " nb_calls=" << nb << " msp=" << msp << " locub=" << locub << " lmxs=" << lmxs << "\n";
    file.close();
}

void vcdim::init_shat_set_orig() {
    shat_set_orig.clear();
    for (node u : shat_set) {
        shat_set_orig.push_back(mapping_to_orig[u]);
    }
}


uint vcdim::compute_shattered_with
    (uint loc_ub,
     std::vector<node>::iterator x_ball_it, // cur. node in array of candidates
     std::vector<node>::iterator x_ball_end, // end of array
     const shat_set_table & sh_par, // table corresponding to current shat set
     uint size, // current shat set size
     bool reverse
     ) {
    node x = *(x_ball_it);
    ++nb_visits_total;
    loc_ub = std::min(loc_ub, local_ub_cont[x]);

    if (loc_ub < (reverse ? upper_bound : lower_bound + 1)) return lower_bound;

    /////////// this should not be useful with reverse :
    if (g.degree(x) + 1 < sh_par.table.size()) return lower_bound; // not shattered : not enough traces to fill the second half of the table
    
    // We add this test to cut the search when upper_bound was reached (may happen quickly with reverse)
    if (lower_bound >= upper_bound) return lower_bound;

    shat_set_table sh(sh_par);
    std::vector<uint> & table = sh.table;
    assert(size + 1 < 8*sizeof(mask)); // mask overflow, vcdim is too high
    mask mask_x = mask(1) << size;
    uint loc_ub_max = 0;
    bool continue_growing = true;

    // minimum size of parts to allow to grow to a shattered set of size ub / lb + 1
    // note that with the previous test on ub vs lb, this does not fail with upper_bound
    uint min_size_part = (1 << ((reverse ? upper_bound - 1 : lower_bound) - size));


    for (node u : g.neighbors(x)) {
        mask y_u = node_mask[u]; // trace of u on parent shat set (without x)
        assert(table[y_u] > 0);
        
        // with reverse, can be moved in an outside loop to run faster (Deg > 2^d)
        if (--table[y_u] < min_size_part) {
            return lower_bound; // cannot grow >= upper_bound
        } else if (table[y_u] <= 1) {
            continue_growing = false; // cannot split into two classes
        }

        y_u ^= mask_x;      // trace with x
        
        ++table[y_u];
        
        if (y_u == (mask_x << 1) - 1) { // u is neighbor of all shat_set
            loc_ub_max = std::max(loc_ub_max, local_ub[u]);
        }
    }
    loc_ub = std::min(loc_ub, loc_ub_max);
    
    for (mask y = mask_x; y < (mask_x << 1); ++y) {
        if (table[y] < min_size_part) {
            return lower_bound; // cannot grow > lower_bound / >= upper_bound
        } else if (table[y] <= 1) {
            continue_growing = false; // cannot split into two classes
        }
    }

    // AT THIS POINT : shat_set + x is shattered; we can update lb, and return if upper-bound is reached
 
    ///// ----------------- reverse makes many visits but not more shattered_sets --> returns before this line ---------  ///

    shat_set.push_back(x);
    ++size;
    ++nb_shattered;
    uint max_shat = size;
    if (update_lower_bound(max_shat)) {
        std::cerr <<"  loc_ub="<< loc_ub
                  <<" : "<< shat_set <<" is shattered\n";

        init_shat_set_orig();
        std::cerr << "(original set is " << shat_set_orig << ")\n";

        assert(is_shattered(shat_set, g));  // slow but safe 
        
        if (lower_bound >= upper_bound) return lower_bound;  
        // may happen quickly with reverse : cut the search immediately
    }
    
    if (continue_growing) {
        for (node y : g.neighbors(x)) node_mask[y] ^= mask_x; // update traces
        uint count_nb_call = 0;
        size_t loop_max_size = (size_t)*x_ball_end - (size_t)*x_ball_it;
        while (++x_ball_it != x_ball_end 
                && max_shat < loc_ub
                && loc_ub > (reverse ? upper_bound - 1 : lower_bound)
                && upper_bound > lower_bound
                ) {
            uint mshat = compute_shattered_with(loc_ub,
                                               x_ball_it, x_ball_end, sh, size, reverse);
            if (mshat > max_shat) { max_shat = mshat; }
            ++count_nb_call;
        }
        init_shat_set_orig();
        write_calls("comp_sh_with.txt", count_nb_call, min_size_part, loc_ub, loop_max_size, shat_set);
        for (node y : g.neighbors(x)) node_mask[y] ^= mask_x; // restore traces
    }
    shat_set.pop_back();
    return max_shat;
}




/* NOTE : 

    we will have to reconstruct the graph at each search (because reduction destroys the graph) ...

    OR better : perform the search on a target graph (has attributes g, h, target), but reduce must only write to this graph
    first ensure it is correct with reduce on the graph, then make another graph
    --> same

    another solution to achieve optimal time (?) on all tests : 
    take initial graph, reduce for lb, then lb + 1, ... then ub 
    (store all intermediate results, just cost of copy ...)

    OR : do this, but only mark nodes; then try to reconstruct the steps in total linear time
    maybe sort of mapping : ub first, then ub - 1 ... and reconstruction consists in
    virtually extending the size of the graph and adding new edges


*/


bool check_target(uint target, uint H_size, uint G_size) {
    return (H_size >= target && G_size >= (uint)(1 << target));
}



uint vcdim::reduce_graph(uint target) {

    uint lowest = 1;

    if (target == 0) {  // not provided in original version
        target = lower_bound + 1;
        lowest = lower_bound + 1;
    }

    bool last_check_target = true;
    std::vector<node> h_nodes;  // high-degree nodes (use field nodes for perfs)
    h_nodes.reserve(g.nb_nodes());
    uint max_nb_reductions = 1 << 5;

    for (uint t = lowest; t <= target && last_check_target; ++t) {
        // we make the reduction for t

        uint least_deg = (1 << (t - 1)) - 1;
        std::cerr << "Taking nodes with degree >= " << least_deg << " (current_target is " << t << ")\n";

        uint H_size = g.nb_nodes();
        uint G_size = g.nb_nodes();
        uint state_size = H_size + G_size;

        std::cerr << " ======================= \n";
        do { // We repeat the following loop while the graph is reducted
            state_size = H_size + G_size;
            
            std::cerr << "Reduction loop beginning with |G|+|H| = " << state_size << "\n";

            h_nodes.clear();  // will contain nodes of H only
            x_ball.clear();  // will contain all nodes of the graph
            for (node u : g.nodes()) {
                if (g.degree(u) >= least_deg) {
                    x_ball.push_back(u);
                    h_nodes.push_back(u);
                }
            }

            // We have to change the partition at each iteration (init does not reduce the size) 
            partition new_part(g.nb_nodes());

            // This builds the partition of neighbors with specific traces:        
            for (node u : h_nodes) { new_part.split_left(g.neighbors(u)); }
            std::cerr << new_part.nb_parts() <<" parts vs "<< g.nb_nodes()
                    <<" nodes, for "<< h_nodes.size() <<" high deg nodes ";

            for (uint i = 0; i < new_part.nb_elts() ; ) {
                // keep one (arbitrary) representant of the part (the first here)
                node u = new_part[i];
                auto [ _, right ] = new_part.part_bounds(u);
                
                if (g.degree(u) < least_deg) {  // careful not to take twice the same vertex
                    x_ball.push_back(u);
                }
                
                i = right; // first index in next part
            }
            assert(x_ball.size() >= new_part.nb_parts());


            std::sort(x_ball.begin(), x_ball.end()); // to allow update of mapping_to_orig
            std::vector<node> mapping(g.nb_nodes(), node(-1));

            /// this is costly
            g = g.induced_subgraph(x_ball, mapping);
            for (uint i=0; i < x_ball.size(); ++i) {
                assert(i <= mapping[i] && (i == 0 || mapping[i-1] <= mapping[i]));
                mapping_to_orig[i] = mapping_to_orig[mapping[i]];
            }

            assert(x_ball.size() == g.nb_nodes());

            H_size = h_nodes.size();
            G_size = g.nb_nodes();
            std::cerr << "Reduction step ending with |H| = " << H_size << ", |G| = " << G_size << " (|H|+|G| = " << H_size + G_size << ")\n";            

        } while (--max_nb_reductions > 0 && state_size > H_size + G_size && check_target(t, H_size, G_size));
        std::cerr << " ======================= \n";


        if (check_target(t, H_size, G_size)) {
            // At this point : g contains non-redundant nodes, h_nodes contains high-degree nodes
            // we use mapping_to_orig : g -> original_graph
            for (node u : g.nodes()) {
                node mu = mapping_to_orig[u];
                highest_target_g[mu] = t;
                if (g.degree(u) >= least_deg) highest_target_h[mu] = t;
            }
        } else { 
            last_check_target = false; 
            target = t - 1;
            std::cerr << "graph was detected too small (t=" << t << ", |H|=" << H_size << ", |G|=" << G_size << ")\n";
        }
    }

    return target;  // was updated accordingly if reduction ub is lower
}


bool vcdim::update_lower_bound(uint lb) {
    if (lb > lower_bound) {
        lower_bound = lb ;
        std::cerr <<"lb="<< lower_bound<<" ub="<< upper_bound <<"\n";
        return true;
    }
    return false;
}

uint vcdim::update_upper_bound() {
    uint nb = 0, loc_ub_max = 0;
    for (node u : g.nodes()) {
        if (local_ub[u] >= loc_ub_max) {
            if (local_ub[u] == loc_ub_max) {
                ++nb;
            } else {
                loc_ub_max = local_ub[u];  // seems to be the interesting local ub ...
                nb = 1;
            }
        }
    }
    assert(loc_ub_max <= upper_bound);
    if (loc_ub_max < upper_bound) {
        upper_bound = loc_ub_max;
        std::cerr <<"lb="<< lower_bound <<" ub="<< upper_bound
                  <<std::endl;
    }
    return nb;
}


void progress(uint xi, size_t sz, uint incr) { // printerr progress [i/sz]

    std::vector<uint> milestones = { 1, 2, 5 };
    for (uint s = 10; s < 100; s+=5) {milestones.push_back(s);} 
    milestones.push_back(98);
    milestones.push_back(99);
    
    for (uint p : milestones) {
        if (xi <= p * sz / 100 && xi + incr > p * sz / 100) {
            std::cerr <<" - "<< p <<"%\n";
            return;
        }
    }
}



// ==================================================
// SOME COMPUTED REDUCTIONS / LOCAL BOUNDS


// THIS computes a local upper bound based on degeneracies in the neighbourhood of each node
// something with binomials : 
std::vector<uint> vcdim::kcore_elim_ub(const std::vector<uint> & rank) {
    
    // =======================================================
    // TODO : introduce coreness attribute, use it and maintain it
    // Compute coreness of each node according to rank order:
    std::vector<uint> higher_deg(g.nb_nodes());
    uint kmax = 0;
    for (node u : g.nodes()) {
        uint ku = 0;
        for (node v : g.neighbors(u)) {
            if (rank[v] > rank[u]) { ++ku; }
        }
        higher_deg[u] = ku;
        kmax = std::max(kmax, ku);
    }
    std::cerr <<"Degeneracy of given ranking: "<< kmax <<"\n";
    std::cerr <<"higher-rank degree distr: ";
    distrib(g.nb_nodes(), [&higher_deg](size_t i) {return higher_deg[i];}).print(std::cerr);
    

    // Compute VC-dim bounds we can obtain :
    // ub_cont (transparent), et nb_k_distr = nb de noeuds avec degen k MAIS réinitialisé à chaque voisinage 
    std::vector<uint> ub_cont(g.nb_nodes()), nb_k_distr(kmax+1,0);
    for (node u : g.nodes()) {
        uint deg = 0, deg_right = 0, deg_left = 0;
        for (uint & nb_k : nb_k_distr) { nb_k = 0; }
        for (node v : g.neighbors(u)) {
            if (rank[v] < rank[u]) {
                nb_k_distr[higher_deg[v]] += 1;
                ++deg_left; // does not count u itself
            } else { ++deg_right; } // counts u itself
            ++deg; // counts u itself
        }
        assert(deg == g.degree(u) + 1);
        assert(deg_left + deg_right == deg);
        uint ub = 2; // upper bound on shat set containing u.
        while (true) { // count traces with u, assuming ub is tight
            uint sum = 0;
            uint deg_excess = 0, prefix_sum = 0; // check count
            uint64_t binom = 1; // (ub-1 choose 0)
            uint64_t uint_max =std::numeric_limits<uint>::max();
            uint i = 1, rem_left = 0, rem_binom = 0;
            for ( ; i < ub && i <= kmax; ++i) {
                if (i > 1) binom = binom * (ub - i + 1) / (i-1);//(ub-1 choose i-1)
                rem_left += nb_k_distr[i];
                assert(binom + rem_binom < uint_max);
                rem_binom += binom;
                prefix_sum += nb_k_distr[i];
                if (rem_left > rem_binom) {
                    // all neighbors counted in rem_left have trace of size at most i, and cannot produce more traces than those counted in rem_binom
                    deg_excess += rem_left - rem_binom;
                    sum += rem_binom;
                    rem_left = 0;
                    rem_binom = 0;
                }
            }
            // count remaining left neighbors:
            sum += rem_left;
            for ( ; i <= kmax; ++i) {
                sum += nb_k_distr[i];
                prefix_sum += nb_k_distr[i];
            }
            // and right neighbors:
            sum += deg_right;
            assert(prefix_sum == deg_left);
            assert(sum + deg_excess == deg); // check our neighbor count
            if (sum < uint(1) << (ub - 1)) { --ub; break; }
            ++ub;
        }
        ub_cont[u] = ub;
    }

    std::cerr <<"kcore_ub_cont distr: ";
    distrib(g.nb_nodes(), [&ub_cont](size_t i) {return ub_cont[i];}).print(std::cerr);
    
    std::cerr <<"kcore_ub_cont distr high deg: ";
    distrib(nodes.size(), [&ub_cont,this](size_t i) {return ub_cont[nodes[i]];}).print(std::cerr);

    return ub_cont;
}













// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// =================  UNUSED FUNCTIONS   
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================
// ===================================================





// ==================================================
// ============= DELETED FUNCTIONS ==================
// ==================================================



// ============= sort_nodes_by_ub_score DELETED in simplify
// ============= deleted sort_kcore_ub
// ============= DELETE compute_vcdim_loc ============= //





// ====================================================
// ============= JUST 0-DEFAULTED THINGS =========== //
// ====================================================


// =======================================
// AND THIS ???
void vcdim::compute_local_upper_bounds(uint nb_opt_max) {
    local_ub_inter.clear(g.nb_nodes());

    for (node u : g.nodes()) {
        

        // Sort neighborhood of u (by processing order)
        x_ball.clear();
        for (node v : g.neighbors(u)) {
            if (in_nodes[v]) { x_ball.push_back(v); }
        }
        std::sort(x_ball.begin(), x_ball.end(),
                  [this](const node u, const node v) {
                      return rank[u] > rank[v]; // small rank last
              });
        

        auto [lb, ub, bs] = local_bounds(x_ball, local_ub_inter[u],
                                         nb_opt_max);
        local_lb[u] = std::max(local_lb[u], lb);
        update_lower_bound(lb);
        if (ub < local_ub[u]) local_ub[u] = std::max(ub, lower_bound);
        ball_size[u] = bs;
        
        if (lower_bound >= upper_bound) break;
    }
}

// =======================================
// AND THIS ???
std::tuple<uint, uint, uint> vcdim::local_bounds(const std::vector<node> & set,
                                                 std::vector<uint> & partial_ub,
                                                 uint nb_opt_max)
{
    partial_ub.clear();
    partial_ub.reserve(set.size() + 1);  // ============== à quoi sert la dernière case ? ==> première = emptyset.
    // partial_ub[i] will contain an upper bound on the size of a shattered subset included in the first i nodes of set.
    partial_ub.push_back(0); // ub=0 when no node is included

    // Max degree among i neighbors with highest degree:
    uint ub_max = 0, lb_max = 0;
    deg_ub_count.clear();
    part.init();
    uint n_split = 0;
    for (node x : set) {
        uint ub = local_ub_cont[x]; // ub of any shattered set containing x
        ub_max = std::max(ub, ub_max);
        
        // max size ubeff of a subset where all nodes have ub >= ubeff:
        ++(deg_ub_count[ub]);
        uint ubeff = ub_max, count = deg_ub_count[ub_max];
        while (count < ubeff) {
            --ubeff;
            count += deg_ub_count[ubeff];
        }

        if (ub > lower_bound) {// consider only shattered sets of size > lower_bound, optim bellow with large nb_opt_max does better
            part.split_left(g.neighbors(x));
            ++n_split;
            shat_set.push_back(x); // we find a shat set if n_split==lb_max
            lb_max = std::max(lb_max, part.dual_vcdim_lower_bound(n_split));
            if (update_lower_bound(lb_max) && n_split == lb_max) {
                std::cerr <<"  "<< shat_set <<" is shattered\n";
            }
        }
        uint ubparts = log_2(part.nb_parts()); // if there exists a shattered subset of size j, there must be at least 2^j parts
        
        if (ubparts < lower_bound) ubparts = lower_bound; // because of above

        partial_ub.push_back(std::min(ubeff, ubparts)); 
    }
    shat_set.clear();

    uint ball_size = part.count_split_elements(); // size of N[set]
    /* for (node y : part) {
         if (local_ub_cont[y] > lower_bound)
            ++ball_size; // count only high deg nodes
       }
    */
    
    uint ub_all = partial_ub[set.size()];

    // Try to improve further ub_all and intermediate bounds:
    uint nb_opt = 0, ub_opt = ub_all, highest_to_improve = ub_all;
    while(nb_opt < nb_opt_max && highest_to_improve > lower_bound) {
        ++nb_opt;
        highest_to_improve = 0;
        part.init();
        uint ubparts = 0, n_split=0;
        uint xi = 0;
        for (node x : set) {
            ++xi;
            uint ub = local_ub_cont[x];
            if (ub >= ub_opt) {
                part.split_left(g.neighbors(x));
                ++n_split;
                lb_max = std::max(lb_max, part.dual_vcdim_lower_bound(n_split));
            }
            ubparts = log_2(part.nb_parts());
            if (partial_ub[xi] >= ub_opt && ubparts < partial_ub[xi]) {
                partial_ub[xi] = std::max(ub_opt - 1, ubparts);
            }
            if (partial_ub[xi] <= ub_opt - 1) {
                highest_to_improve = partial_ub[xi]; // partial_ub is in non-decreasing order
            }
        }
        ub_opt = highest_to_improve;
    }
    //if (nb_opt > 1) { std::cerr << nb_opt; }

    ub_all = partial_ub[set.size()];
    
    return { lb_max, ub_all, ball_size };
}




void vcdim::sparse_ub_cont(uint incr, bool ball2) {
    std::vector<uint> ball_seen(g.nb_nodes(), false);

    std::cerr <<"sparse_ub_cont begin\n";

    for (uint xi = 0; xi < nodes.size(); xi += incr) { 
        node x = nodes[xi]; 
        progress(xi, nodes.size(), incr);

        if (local_ub_cont[x] > lower_bound) {

            uint ub = log_2(g.nb_nodes());

            if (ball2) {
                // Compute B(x,2) 
                x_ball.clear();
                for (node v : g.neighbors(x)) {
                    if (g.degree(v) + 1 <= lower_bound) continue; 
                    // if a shat. set of size > lower_bound contains x and y, 
                    // some node v must be neighbor of all shat. set and thus has deg+1 > lower_bound
                    for (node y : g.neighbors(v)) {
                        if ( ( ! ball_seen[y] ) // already added
                             && in_nodes[y] // high deg. node
                             && local_ub_cont[y] > lower_bound // larger shat set
                             ) {
                            x_ball.push_back(y);
                            ball_seen[y] = true;
                        }
                    }
                }
                for (node y : x_ball) { ball_seen[y] = false; }
                std::sort(x_ball.begin(), x_ball.end(),
                          [this,x](const node u, const node v) {
                              return u == x || (v != x && rank[u] < rank[v]);
                          });
                assert(x_ball.front() == x);

                ub = compute_shattered_with(local_ub_cont[x], x_ball.begin(),
                                            x_ball.end(), empty_shat_set, 0);
            } else {
                ub = compute_shattered_with(local_ub_cont[x], nodes.begin()+xi,
                                            nodes.end(), empty_shat_set, 0);
            }
            
            local_ub_cont[x] = ub;
        }
    }

    std::cerr <<"sparse_ub_cont done\n";
}


void vcdim::init_bounds(bool print) {

    uint loc_ub_max = 0;

    for (node u : g.nodes()) {

        // sort N[u] by decr degree:
        x_ball.clear();
        for (node v : g.neighbors(u)) { x_ball.push_back(v); }
        std::sort(x_ball.begin(), x_ball.end(),
                  [this](const node u, const node v) {
                      return g.degree(u) > g.degree(v); // high deg first
                  });

        // bound size of shattered sets included in N[u]:
        auto [lb, ub, bsize] = local_bounds(x_ball, local_ub_inter[u], 0);
        local_lb[u] = std::max(lb, local_lb[u]);
        local_ub[u] = std::min(ub, local_ub[u]);
        ball_size[u] = bsize; // size of the ball B(u,2) of radius 2

        if (local_ub[u] > loc_ub_max) {
            loc_ub_max = local_ub[u];
            std::cerr <<"lb="<< lower_bound<<" loc_ub_max="<< loc_ub_max <<"\n";
        }

    }

    uint deg_ub = upper_bound;
    std::cerr << "degree_ub="<< upper_bound <<"\n";
    std::cerr << "local_ub="<< loc_ub_max <<"\n";
    assert(loc_ub_max <= upper_bound);
    upper_bound = loc_ub_max;    
    uint degen = g.degeneracy();
    std::cerr <<"  degeneracy: "<< degen <<"\n";
    std::cerr << "degen_ub="<< degen + 1 <<"\n";
    if (degen + 1 < upper_bound) {
        upper_bound = degen + 1;
    }
    std::cerr <<"lb="<< lower_bound <<" ub="<< upper_bound <<"\n";
        
    // Only high deg nodes can be in a large shattered set:
    nodes.clear();
    for (node u : g.nodes()) {
        if (local_ub_cont[u] > lower_bound) {
            nodes.push_back(u);
            in_nodes[u] = true;
        }
    }
    
    std::cerr <<"  local_lb: ";
    distrib(g.nb_nodes(),
            [this](size_t i) { return local_lb[i]; }).print(std::cerr);
    std::cerr <<"  local_ub: ";
    distrib(g.nb_nodes(),
            [this](size_t i) { return local_ub[i]; }).print(std::cerr);
    std::cerr <<"  local_ub_cont: ";
    distrib(g.nb_nodes(),
            [this](size_t i) { return local_ub_cont[i]; }).print(std::cerr);

    std::vector<uint> high_deg_ubs;
    for (node u : g.nodes()) {
        if (local_ub_cont[u] > lower_bound) {
            high_deg_ubs.push_back(local_ub_cont[u]);
        }
    }


    std::cerr <<"  local_ub_cont high deg only: ";
    distrib(high_deg_ubs).print(std::cerr);
    
    std::cerr << nodes.size() <<" nodes with degree >= 2^lb-1 = "
              << ((1 << lower_bound) - 1) <<"\n";

    if (print) {
        std::cout<< lower_bound
                 <<" "<< loc_ub_max
                 <<" "<< deg_ub
                 <<" "<< log_2(g.nb_nodes())
                 <<" "<< degen+1
                 <<"\n";
    }

}


// ====================================================
// ============== UNUSED WITH STANDARD COMMAND ====== //
// ====================================================


bool exists_subset_shattered(const graph& g, partition& p,
                             const set_elts& neighb,
                             uint i, uint size, set_sets& s);
    

// THIS should be the very basic algorithm for computing the VCdim
uint vcdim_lower_bound(const graph& g, const bool exact_vcdim) {
    uint lb = 0, ub = log_2(g.nb_nodes());
    partition p(g.nb_nodes());

    uint delta = 0;
    for (node u : g.nodes()) {
        if (g.degree(u) > delta) delta = g.degree(u);
    }
    if (1 + log_2(delta + 1) < ub) { ub = 1 + log_2(delta + 1); }
    std::cerr <<" ub="<< ub <<std::endl;
    
    uint loc_ub_max = 0;
    
    for (node u : g.nodes()) {

        if (g.degree(u) <= lb) continue;

        uint l = p.dual_vcdim_lower_bound(g, g.neighbors(u));

        uint d = 0;
        for (node v : g.neighbors(u)) {
            if (g.degree(v) > d) d = g.degree(v);
        }

        uint loc_ub = std::min(log_2(p.nb_parts()), 1+log_2(d+1));
        if (loc_ub > loc_ub_max) {
            loc_ub_max = loc_ub;
            std::cerr <<" ub="<< ub
                      <<" loc_ub_max="<< loc_ub_max <<std::endl;
        }
        
        if (exact_vcdim && l < loc_ub) {
            set_sets s;
            for (uint sh = l+1; sh <= loc_ub; ++sh) {
                s.clear();
                if (exists_subset_shattered(g, p, g.neighbors(u),
                                            0, sh, s)) {
                    l = sh;
                    if (l > lb) {
                        std::cerr <<"  "<< s <<" is shattered\n";
                    }
                } else {
                    break;
                }
            }
        }
        
        if (l > lb) {
            lb = l ;
            std::cerr <<"lb="<< lb <<" ub="<< ub
                      <<" (at u="<< u
                      <<" deg "<< g.degree(u)
                      <<" d="<< d <<" loc_ub="<< loc_ub
                      <<" loc_ub_max="<< loc_ub_max
                      <<")\n";
        }
        
        if (lb >= ub) break;

    }
    std::cerr <<"lb="<< lb <<" ub="<< ub
              <<" loc_ub_max="<< loc_ub_max <<std::endl;
    return lb;
}

bool exists_subset_shattered(const graph& g, partition& p,
                             const set_elts& neighb,
                             uint i, uint size, set_sets& s) {
    if (s.size() == size) {
        return p.dual_shattered(g, s);
    } else {
        for (uint j=i; j < neighb.size(); ++j) {
            s.push_back(neighb[j]);
            if (exists_subset_shattered(g, p, neighb, j+1, size, s)) {
                return true;
            }
            s.pop_back();
        }
        return false;
    }
}

uint64_t vcdim::compute_nb_shattered(uint lb) {

    // Compute degrees and associated local upper bounds.
    
    init_ub_cont();
    
    // --------- Only high deg nodes can be part of a large shattered set ---

    lower_bound = lb;
    
    nodes.clear();
    for (node u : g.nodes()) {
        if (local_ub_cont[u] > lb) {
            nodes.push_back(u);
            in_nodes[u] = true;
        }
    }
    std::cerr << nodes.size() <<" nodes with degree >= 2^lb-1 = "
              << ((1 << lb) - 1) <<"\n";

    // node ordering does not matter here

    for (uint i = 0; i < nodes.size(); ++i) { rank[nodes[i]] = i;}

    // ---- Main loop: scan all shattered subsets of high deg nodes --------

    std::vector<uint> ball_seen(g.nb_nodes(), false);

    nb_shattered = 0;
    nb_visits_total = 0;
    
    for (uint xi = 0; xi < nodes.size(); ++xi) { 
        node x = nodes[xi]; // Search shattered sets S containing x and nodes after x:
        assert(rank[x] == xi);
        progress(xi, nodes.size(),1);

        x_ball.clear();
        for (node v : g.neighbors(x)) {
            for (node y : g.neighbors(v)) {
                if ( ( ! ball_seen[y] ) // already added
                     && rank[y] >= xi // y comes after x in the ordering
                     && local_ub_cont[y] > lb // high degree node
                     ) {
                    x_ball.push_back(y);
                    ball_seen[y] = true;
                }
            }
        }
        for (node y : x_ball) { ball_seen[y] = false; }
        std::sort(x_ball.begin(), x_ball.end(),
                  [this](const node u, const node v) {
                      return rank[u] < rank[v];
                  });
        assert(x_ball.front() == x);

        compute_shattered_all(x_ball.begin(), x_ball.end(),
                              empty_shat_set, 0);

    }
    
    std::cerr <<"nb_shattered="<< nb_shattered <<"\n";
    std::cerr <<"nb_visits_total="<< nb_visits_total <<"\n";

    return lower_bound;

}

uint vcdim::compute_shattered_all
    (std::vector<node>::iterator x_ball_it, // cur. node in array of candidates
     std::vector<node>::iterator x_ball_end, // end of array
     const shat_set_table & sh_par, // table corresponding to current shat set
     uint size // current shat set size
     ) {
    node x = *(x_ball_it);
    ++nb_visits_total;
    if (g.degree(x) + 1 < sh_par.table.size()) return lower_bound; // not shattered : not enough traces to fill the second half of the table
    shat_set_table sh(sh_par);
    std::vector<uint> & table = sh.table;
    assert(size + 1 < 8*sizeof(mask)); // mask overflow, vcdim is too high
    mask mask_x = mask(1) << size;
    bool continue_growing = true;
    uint min_size_part = 1; // minimum size of parts of a shattered set
    for (node u : g.neighbors(x)) {
        mask y_u = node_mask[u]; // trace of u on parent shat set (without x)
        assert(table[y_u] > 0);
        table[y_u] -= 1; // was counted before adding x
        if (table[y_u] < min_size_part) {
            return lower_bound; // not shattered
        } else if (table[y_u] <= 1) {
            continue_growing = false; // cannot split into two classes
        }
        y_u ^= mask_x;      // trace with x
        table[y_u] += 1; // one more neighbor with trace y_u
    }
    for (mask y = mask_x; y < (mask_x << 1); ++y) {
        if (table[y] < min_size_part) {
            return lower_bound; // not shattered
        } else if (table[y] <= 1) {
            continue_growing = false; // cannot split into two classes
        }
    }
    shat_set.push_back(x);
    ++size;
    ++nb_shattered;
    uint max_shat = size;
    if (update_lower_bound(max_shat)) {
        std::cerr << shat_set <<" is shattered\n";
    }
    if (continue_growing) {
        for (node y : g.neighbors(x)) node_mask[y] ^= mask_x; // update traces
        while (++x_ball_it != x_ball_end) {
            uint mshat = compute_shattered_all(x_ball_it, x_ball_end, sh, size);
            if (mshat > max_shat) { max_shat = mshat; }
        }
        for (node y : g.neighbors(x)) node_mask[y] ^= mask_x; // restore traces
    }
    shat_set.pop_back();
    return max_shat;
}


void vcdim_unit() {
    std::cout <<"------------------- vcdim::unit --------------------\n";

    graph g;
    std::vector<std::vector<int> > edges = {
        {0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 4}, {2, 5}, {3,6},
        {7, 0}, {7, 1}, {8, 1}, {8, 2}, {9, 2}, {9, 0}, {10, 6}
    }; // {0, 1, 2} is shattered
    for (auto pair : edges) { g.add_edge(pair[0], pair[1]); }

    vcdim vcg(g);
    std::cout <<"vcdim g = "<< vcg.compute_vcdim() << std::endl;
    


    std::ifstream ifs("../unit_data/BIOGRID-SYSTEM-Dosage_Rescue-3.4.145.bcc.edgelist");
    graph bio(ifs);
    ifs.close();

    vcdim vc(bio);
    uint glb = vc.greedy_vcdim_lb(1);
    std::cout <<"greedy_lb = "<< glb <<"\n";

    uint comp_dim_bio = vc.compute_vcdim();
    std::cout <<"vcdim bio = "<< comp_dim_bio << std::endl;
    assert(comp_dim_bio == 4);
    
    partition p(bio.nb_nodes());
    set_sets s{1256, 952, 913, 709};
    bool shat = p.dual_shattered(bio, s);
    std::cout << s << (shat ? " is" : " is not") <<" shattered\n";
    assert(shat);

    std::cerr <<"N[709] = "<< bio.neighbors(709) <<std::endl;
    std::cerr <<"N[1256] = "<< bio.neighbors(1256) <<std::endl;
    set_sets s2{1256, 709};
    shat = p.dual_shattered(bio, s2);
    std::cout << s2 << (shat ? " is" : " is not") <<" shattered\n";
    assert(shat);
    
    s.push_back(794);
    shat = p.dual_shattered(bio, s);
    std::cout << s << (shat ? " is" : " is not") <<" shattered\n";
    assert( ! shat);
    
    set_sets s6{1416, 221, 709, 952, 702, 453};
    bool shat6 = p.dual_shattered(bio, s6);
    std::cout << s6 << (shat6 ? " is" : " is not") <<" shattered\n";
    
}
