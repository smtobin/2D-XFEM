#include "solver.hpp"

#include "NeoHookeanNodeForceFactor.hpp"

#include <gtsam/inference/Symbol.h>

#include <vector>

Solver::Solver(const Mesh* mesh)
    : _mesh(mesh)
{

}

void Solver::setNodeFixed(unsigned n_idx)
{
    const std::vector<Vec2r>& nodes = _mesh->initialNodes();

    gtsam::Key key = gtsam::Symbol('n', n_idx);
    auto fixed_prior_noise = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(1e-5, 1e-5));
    _graph.addPrior(key, nodes[n_idx], fixed_prior_noise);
}


void Solver::buildGraph()
{
    // add values for cut parameters
    _values.insert(gtsam::Symbol('c', 0), Vec2r(-10, -10));
    _values.insert(gtsam::Symbol('c', 1), Vec2r(10, -10));

    // add factors for each node in the mesh
    const std::vector<Vec2r>& nodes = _mesh->initialNodes();
    const std::vector<std::vector<unsigned>>& adjacent_nodes = _mesh->adjacentNodes();

    auto model = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(0.01, 0.01));

    for (unsigned i = 0; i < nodes.size(); i++)
    {
        std::vector<gtsam::Key> keys;
        for (unsigned j = 0; j < adjacent_nodes[i].size(); j++)
        {
            keys.push_back(gtsam::Symbol('n', adjacent_nodes[i][j]));
        }

        keys.push_back(gtsam::Symbol('c', 0));
        keys.push_back(gtsam::Symbol('c', 1));

        _graph.emplace_shared<NeoHookeanNodeForceFactor>(model, keys, i, _mesh);
    }

    // add initial values
    for (unsigned i = 0; i < nodes.size(); i++)
    {
        gtsam::Key key = gtsam::Symbol('n', i);
        _values.insert(key, nodes[i]);
    }

    // add weak prior for all phantom nodes
    auto phantom_prior_noise = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(100, 100));
    for (unsigned i = _mesh->numNormalNodes(); i < nodes.size(); i++)
    {
        gtsam::Key key = gtsam::Symbol('n', i);
        _graph.addPrior(key, nodes[i], phantom_prior_noise);
    }

}

void Solver::solve()
{
    gtsam::GaussNewtonParams parameters;
    // Stop iterating once the change in error between steps is less than this value
    parameters.relativeErrorTol = 1e-5;
    // Do not perform more than N iteration steps
    parameters.maxIterations = 100;
    // Create the optimizer ...
    gtsam::GaussNewtonOptimizer optimizer(_graph, _values, parameters);

    gtsam::Values result = optimizer.optimize();
    result.print("Final Result:\n");
}