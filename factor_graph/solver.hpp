#pragma once

#include "mesh.hpp"
#include "NeoHookeanNodeForceFactor.hpp"

#include <gtsam/nonlinear/NonlinearFactorGraph.h>
#include <gtsam/nonlinear/GaussNewtonOptimizer.h>
#include <gtsam/nonlinear/Marginals.h>
#include <gtsam/nonlinear/Values.h>

/** Responsible for building and solving the factor graph. */
class Solver
{
private:
    /** The factor graph. */
    gtsam::NonlinearFactorGraph _graph;

    /** The variables in the graph. Initialized from the initial nodes in the mesh */
    gtsam::Values _values;

    /** Updated variables after the solve */
    gtsam::Values _solved_values;

    /** The mesh. Used to create the graph topology. */
    const Mesh* _mesh;

    /** External nodal forces */
    std::vector<Vec2r> _external_forces;

    /** Whether a given node is fixed */
    std::vector<uint8_t> _is_node_fixed;

    /** Store node force factors so that we can update them */
    std::vector<std::shared_ptr<NeoHookeanNodeForceFactor>> _node_force_factors;
    
public:
    /** Initialize the solver with a mesh. */
    Solver(const Mesh* mesh);

    /** Expose the internal values. */
    const gtsam::Values& values() const { return _values; }
    const gtsam::Values& solvedValues() const { return _solved_values; }

    /** Sets the node "fixed" by adding a large prior with its current position */
    void setNodeFixed(unsigned n_idx);

    /** Sets the external point force for a node. */
    void setNodeExternalForce(unsigned n_idx, const Vec2r& f);

    /** Builds the graph based on the current state of the mesh. 
     * Creates one NeoHookeanNodeForceFactor for each node (and phantom node) in the mesh.
    */
    void buildGraph();

    /** Solves the nonlinear equations with Newton-Raphson */
    void solve();
};