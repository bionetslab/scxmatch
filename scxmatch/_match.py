import numpy as np
import graph_tool.all as gt
from scipy.spatial.distance import cdist as cpu_cdist
from scipy.sparse import csr_matrix, tril, triu, issparse
import scanpy as sc


try:
    from cupyx.scipy.spatial.distance import cdist as gpu_cdist
    import cupy as cp
    GPU = True
    print("found cupy installation, will try use the GPU to calculate the full distance matrix.")
except:
    from scipy.spatial.distance import cdist as cpu_cdist
    GPU = False
    print("will use the CPU to calculate the distance matrix.")
    pass



def _kNN(adata, k, metric):
    print("calculating kNN graph.")
    if issparse(adata.X):
        adata.X = adata.X.toarray()  # Convert only if it's sparse
    sc.pp.neighbors(adata, n_neighbors=k, metric=metric, n_pcs=0)




def _calculate_distances(samples, metric):
    if not isinstance(samples, np.ndarray):  # Check if it's a scipy sparse matrix
        samples = samples.toarray()

    try:
        if GPU:
            print("trying to use GPU to calculate distance matrix.")
        distances = cp.asnumpy(gpu_cdist(cp.array(samples), cp.array(samples), metric=metric)) 

    except:
        if GPU:
            print("using CPU to calculate distance matrix due to chosen metric.")
        else:
            print("using CPU to calculate distance matrix.")
        distances = cpu_cdist(samples, samples, metric=metric)

    num_samples = len(samples)

    if num_samples % 2 != 0: # with an uneven number of samples, a minimal-distance column is added 
        distances = np.pad(distances, [(0, 1), (0, 1)], mode='constant', constant_values=0)
        num_samples += 1

    # Shift by 1 so that zero distances (duplicate samples, padding column) are
    # kept as edges instead of being dropped as implicit zeros of the sparse
    # matrix. All maximum-cardinality matchings have the same number of edges,
    # so a constant shift does not change which of them has minimum weight.
    distances = distances + 1
    np.fill_diagonal(distances, 0)  # no self-loops
    return distances


def _extract_matching(matching_map):
    # Unmatched vertices are marked with the largest int64 value.
    partners = matching_map.get_array()
    num_vertices = len(partners)
    return [(v, int(p)) for v, p in enumerate(partners) if v < p < num_vertices]



def _construct_graph_from_distances(distances):
    num_samples = distances.shape[0]
    print("creating distance graph with", num_samples, "samples")
    transposed_distances = distances.transpose()
    combined_distances = np.maximum(distances, transposed_distances)
    sparse_weights = csr_matrix(combined_distances)
    G = gt.Graph(sparse_weights, directed=False)
    return G


def _construct_graph_via_kNN(adata):
    distances = adata.obsp["distances"]
    distances.data = distances.data + 1 # keep zero distances as edges, see _calculate_distances
    # the following seems a little cumbersome, however, if you pass a 
    # csr matrix to the graph-tool Graph constructor with directed=False, 
    # it will automatically ignore the lower diagonal. The distances matrix 
    # is technically directed, because a can be b's closest neighbor while b is not a's.
    # For the maximum cardinality minimum weight matching, we are generous and make all
    # directed edges undirected edges. 

    lower_tri = tril(distances)
    upper_tri = triu(distances)

    transposed_lower_tri = lower_tri.transpose()
    sparse_distances = transposed_lower_tri.maximum(upper_tri)

    G = gt.Graph(sparse_distances, directed=False) 
    return G


def _match(G, num_samples):
    # minimize=True: minimum total distance among all maximum-cardinality matchings
    # (exact blossom algorithm, graph-tool >= 4). Maximizing transformed weights
    # instead does not guarantee maximum cardinality on sparse (kNN) graphs.
    matching = gt.maximum_weight_matching(G, G.edge_properties["weight"], minimize=True)
    matching_list = _extract_matching(matching)
    matching_list = [p for p in matching_list if ((p[0] < num_samples) and (p[1] < num_samples))]
    return matching_list
            

def _add_partners_to_adata(adata, subset, matching_list, reference, test_group):
    if reference is None:
        ref_string = "rest"
    else:
        ref_string = "_".join([str(r) for r in reference])
    
    test_string = "_".join([str(t) for t in test_group])
    
    adata.obs[f"XMatch_partner_{test_string}_vs_{ref_string}"] = np.nan
    adata.obs[f"XMatch_partner_{test_string}_vs_{ref_string}"] = adata.obs[f"XMatch_partner_{test_string}_vs_{ref_string}"].astype("object")

    for sample_a, sample_b in matching_list:
        sampla_a_index = subset.obs.iloc[sample_a].name
        sampla_b_index = subset.obs.iloc[sample_b].name
        adata.obs.loc[sampla_a_index, f"XMatch_partner_{test_string}_vs_{ref_string}"] = sampla_b_index
        adata.obs.loc[sampla_b_index, f"XMatch_partner_{test_string}_vs_{ref_string}"] = sampla_a_index