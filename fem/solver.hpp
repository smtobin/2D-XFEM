#pragma once

#include "mesh.hpp"

#include <unordered_set>

/** Takes a mesh and load conditions, and solves the quasistatic problem. */
struct Solver
{
    /** The mesh */
    Mesh* mesh;

    /** External nodal forces */
    std::vector<Vec2r> external_forces;

    /** Initialize the solver with a mesh. */
    Solver(Mesh* mesh);

    /** Sets the external point force for a node. */
    void setNodeExternalForce(unsigned n_idx, const Vec2r& f) { external_forces[n_idx] = f; }

    /** Solves the nonlinear equations with Newton-Raphson */
    void solve();
};