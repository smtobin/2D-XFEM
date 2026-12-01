
#pragma once

#include "common.hpp"

#include <gtsam/nonlinear/Values.h>

#include <vector>
#include <unordered_set>
#include <optional>

/** Represents an edge in the mesh.
 * n1 < n2
 */
struct Edge
{
    unsigned n1;
    unsigned n2;

    Edge(unsigned n1_, unsigned n2_)
        : n1(std::min(n1_, n2_)), n2(std::max(n1_, n2_))
    {}

    bool operator==(const Edge& other) const
    {
        return (other.n1 == n1) && (other.n2 == n2);
    }
};

struct EdgeHash
{
    size_t operator()(const Edge& e) const {
        auto h1 = std::hash<unsigned>{}(e.n1);
        auto h2 = std::hash<unsigned>{}(e.n2);
        // Better mixing than simple XOR
        return h1 ^ (h2 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2));
    }
};

/** Represents a fragment of a triangular element
 * This generalizes both full elements and cut fragments.
 */
struct TriangleElementFragment
{
    unsigned nodes[3];
    std::vector<Vec2r> region_barys;
    Real A0;
};

/** Represents an element in the mesh. */
struct TriangleElement
{
    unsigned nodes[3];
    Mat2r Dm_inv;
    Real A0;
    std::vector<TriangleElementFragment> fragments;
};

/** Stores a Jacobian block between two 2-DOF values */
struct Jacobian2
{
    gtsam::Key v1;
    gtsam::Key v2;
    Mat2r J;
};

/** Struct for returning internal force and force Jacobians wrt adjacent nodes. */
struct ForceAndJacobians
{
    Vec2r force;
    std::vector<Jacobian2> jacobians;
};

/** Struct for _elementFragmentWithNode, which also computes gradients of the fragment area with respect to cut parameters. */
struct ElementFragmentAndAreaGradients
{
    bool has_node;  // whether or not the fragment has the node we care about
    TriangleElementFragment frag;   // the element fragment
    Real alpha;
    Real beta;
    Vec2r dalpha_dcutp1;
    Vec2r dbeta_dcutp1;
    Vec2r dA_dcutp1;    // gradient of fragment area wrt the first cut node
    Vec2r dA_dcutp2;    // gradient of fragment area wrt the second cut node
};



/** Stores and does computations on a collection of triangle elements.
 * Creates all phantom nodes upon initialization - nodes [0, _initial_num_nodes) are original nodes and [_initial_num_nodes, 2*_initial_num_nodes) are phantom nodes for XFEM.
 */
class Mesh
{
private:
    /** Element storage */
    std::vector<TriangleElement> _elements;

    /** Node storage */
    unsigned _initial_num_nodes;
    std::vector<Vec2r> _initial_nodes;

    /** List of edges in the mesh
     * These are tested for intersections with cuts.
     */
    std::unordered_set<Edge, EdgeHash> _edges;

    /** Per-node element adjacency.
     */
    std::vector<std::vector<unsigned>> _node_elements;

    /** Node adjacency lists.
     * Stores a set of adjacent nodes to a given node.
     */
    std::vector<std::vector<unsigned>> _adjacent_nodes;

    /** Track which nodes have displacement BCs */
    std::unordered_set<unsigned> _nodes_w_displacement_BCs;

    /** Material properties - Lame parameters */
    Real _lambda;
    Real _mu;

public:
    /** Creates a square mesh, with bottom left corner at (0,0). */
    Mesh(Real side_length, unsigned num_elements_per_side, Real lambda, Real mu);

    /** Data accessors */
    unsigned numNormalNodes() const { return _initial_num_nodes; }
    const std::vector<Vec2r>& initialNodes() const { return _initial_nodes; }
    const std::vector<std::vector<unsigned>>& adjacentNodes() const { return _adjacent_nodes; }
    const std::vector<TriangleElement>& elements() const { return _elements; }

    /** Assembles global stiffness matrix */
    MatXr assembleStiffnessMatrix(const gtsam::Values& values) const;

    /** Assembles global internal force vector */
    VecXr assembleInternalForces(const gtsam::Values& values) const;

    /** Computes internal force for a given node. */
    ForceAndJacobians nodeInternalForceAndJacobians(unsigned n_idx, const gtsam::Values& values) const;

    /** Helper function for determining element fragments that affect the specified node, and the gradients of the fragment areas.
     * Can also be used just to get the fragments for a given element.
     */
    std::vector<ElementFragmentAndAreaGradients> _elementFragmentWithNode(unsigned n_idx, unsigned e_idx, const gtsam::Values& values) const;

    /** Prescribes a node to be fixed (i.e. zero displacement) */
    void setNodeFixed(unsigned n_idx) { _nodes_w_displacement_BCs.insert(n_idx); }

private:
    void _createElement(unsigned n1, unsigned n2, unsigned n3);
    void _createEdgesList();
    void _createAdjacencyStructures();

    

    /** Helper funciton that computes internal force for an element fragment */
    Vec6r _elementFragmentInternalForce(const TriangleElement& elem, const TriangleElementFragment& frag, const gtsam::Values& values) const;

    /** Helper function that computes stiffness matrix for an element fragment */
    Mat6r _elementFragmentStiffnessMatrix(const TriangleElement& elem, const TriangleElementFragment& frag, const gtsam::Values& values) const;

};