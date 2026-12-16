"""Regression tests for the matching step.

graph-tool < 4 `max_cardinality_matching(weight=..., minimize=False)` returned a
maximum-weight matching that was not always of maximum cardinality, so on sparse
kNN graphs some samples were left unmatched although a larger matching existed.
"""
import numpy as np
import anndata as ad
import pytest
import graph_tool.all as gt
from scipy.sparse import csr_matrix

from scxmatch._match import (
    _calculate_distances,
    _construct_graph_from_distances,
    _construct_graph_via_kNN,
    _match,
)


def _knn_matching(distances):
    """Run the kNN code path on a given (sparse) distance matrix."""
    n = distances.shape[0]
    adata = ad.AnnData(np.zeros((n, 1)))
    adata.obsp["distances"] = csr_matrix(distances)
    return _match(_construct_graph_via_kNN(adata), n)


def _max_cardinality(distances):
    """Size of a maximum-cardinality matching, ignoring weights (graph-tool)."""
    n = distances.shape[0]
    G = gt.Graph(csr_matrix(np.triu(distances + distances.T)), directed=False)
    partners = gt.maximum_cardinality_matching(G).get_array()
    return int((partners < n).sum()) // 2


def _check_matching(pairs, distances):
    vertices = [v for p in pairs for v in p]
    assert len(vertices) == len(set(vertices)), "a vertex is matched twice"
    for a, b in pairs:
        assert distances[a, b] > 0 or distances[b, a] > 0, f"({a}, {b}) is not an edge"


def test_path_graph_max_cardinality():
    # Path 0-1-2-3 with distances 10, 1, 10. The single cheap edge (1, 2) is
    # not a maximum-cardinality matching; {(0, 1), (2, 3)} is.
    D = np.zeros((4, 4))
    for a, b, d in [(0, 1, 10), (1, 2, 1), (2, 3, 10)]:
        D[a, b] = d
    pairs = _knn_matching(D)
    assert len(pairs) == _max_cardinality(D) == 2
    assert sorted(pairs) == [(0, 1), (2, 3)]


def test_min_distance_among_max_cardinality():
    # 4-cycle: both perfect matchings have 2 edges, {(0,1),(2,3)} is cheaper.
    D = np.zeros((4, 4))
    for a, b, d in [(0, 1, 1), (1, 2, 5), (2, 3, 1), (3, 0, 5)]:
        D[a, b] = d
    assert sorted(_knn_matching(D)) == [(0, 1), (2, 3)]


def test_duplicate_samples_are_matched():
    # Samples 0 and 1 are identical (distance 0). That edge must not be lost as
    # an implicit zero of the sparse matrix, or 0 and 1 get matched to 2 and 3.
    X = np.array([[0.0], [0.0], [10.0], [11.0]])
    pairs = _match(_construct_graph_from_distances(_calculate_distances(X, "euclidean")), 4)
    assert sorted(pairs) == [(0, 1), (2, 3)]


@pytest.mark.parametrize("seed", range(100))
def test_random_sparse_graphs_match_networkx(seed):
    nx = pytest.importorskip("networkx")
    rng = np.random.default_rng(seed)
    n = int(rng.integers(6, 30))
    X = rng.normal(size=(n, 5))
    full = np.linalg.norm(X[:, None] - X[None], axis=-1)
    mask = np.triu(rng.random((n, n)) < 0.25, 1)
    D = np.where(mask, full, 0.0)

    pairs = _knn_matching(D)
    _check_matching(pairs, D)

    # cardinality: unweighted maximum-cardinality matching (graph-tool)
    assert len(pairs) == _max_cardinality(D)

    # reference: maximum-cardinality, minimum-distance matching
    sym = D + D.T
    C = sym.max() + 1
    ref = nx.max_weight_matching(
        nx.from_numpy_array(np.where(sym > 0, C - sym, 0.0)), maxcardinality=True
    )
    assert len(pairs) == len(ref)
    assert sum(sym[a, b] for a, b in pairs) == pytest.approx(sum(sym[a, b] for a, b in ref))


@pytest.mark.parametrize("n", [2, 3, 7, 10, 25])
def test_full_distance_matching_is_perfect(n):
    X = np.random.default_rng(n).normal(size=(n, 4))
    pairs = _match(_construct_graph_from_distances(_calculate_distances(X, "euclidean")), n)
    assert len(pairs) == n // 2
    assert all(a < n and b < n for a, b in pairs)
