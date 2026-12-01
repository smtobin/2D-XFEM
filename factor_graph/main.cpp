#include <gtsam/geometry/Pose2.h>
#include <gtsam/inference/Key.h>
#include <gtsam/slam/BetweenFactor.h>
#include <gtsam/nonlinear/NonlinearFactorGraph.h>
#include <gtsam/nonlinear/GaussNewtonOptimizer.h>
#include <gtsam/nonlinear/Marginals.h>
#include <gtsam/nonlinear/Values.h>

#include <iostream>

#include "mesh.hpp"
#include "solver.hpp"
#include "visualization.hpp"

using namespace std;
using namespace gtsam;

int main()
{
    // arbitrary material parameters
    Real E = 100;
    Real nu = 0.4;
    Real lambda = E*nu / ( (1+nu)*(1-2*nu) );
    Real mu = E / (2*(1+nu));

    // create mesh
    unsigned elems_per_side = 2;
    Mesh mesh(1, elems_per_side, lambda, mu);
    unsigned topright = mesh.numNormalNodes() - 1;

    std::cout << "Num 'normal' nodes: " << mesh.numNormalNodes() << std::endl;

    Solver solver(&mesh);

    // fix left edge
    for (unsigned i = 0; i < elems_per_side+1; i++)
    {
        solver.setNodeFixed(i); 
    }

    solver.setNodeExternalForce(topright, Vec2r(0,10));

    solver.buildGraph();

    solver.solve();

    std::vector<const Mesh*> meshes = {&mesh};
    std::vector<std::string> mesh_names = {"Mesh"};
    Visualization viz(meshes, mesh_names, solver.solvedValues());
    viz.show();
}