#include "solver.hpp"

#include <gtsam/inference/Symbol.h>

#include <vector>

Solver::Solver(const Mesh* mesh)
    : _mesh(mesh)
    , _external_forces(mesh->initialNodes().size(), Vec2r::Zero())
    , _is_node_fixed(mesh->initialNodes().size(), false)
{

}

void Solver::setNodeFixed(unsigned n_idx)
{
    if (_is_node_fixed[n_idx])
        return;

    const std::vector<Vec2r>& nodes = _mesh->initialNodes();
    _is_node_fixed[n_idx] = true;

    gtsam::Key key = gtsam::Symbol('n', n_idx);
    auto fixed_prior_noise = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(1e-5, 1e-5));
    _graph.addPrior(key, nodes[n_idx], fixed_prior_noise);

    /** 
     * TODO: (12/1/26)
     */
    // I don't think this is justified, but for horizontal cuts I think it's fine
    gtsam::Key phantom_key = gtsam::Symbol('n', n_idx + _mesh->numNormalNodes());
    _graph.addPrior(phantom_key, nodes[n_idx + _mesh->numNormalNodes()], fixed_prior_noise);
    _is_node_fixed[n_idx + _mesh->numNormalNodes()] = true;
}

void Solver::setNodeExternalForce(unsigned n_idx, const Vec2r& f)
{
    _external_forces[n_idx] = f;
    if (!_node_force_factors.empty())
    {
        _node_force_factors[n_idx]->setExternalForce(f);
    }
}


void Solver::buildGraph()
{
    // add values for cut parameters
    gtsam::Key cut_key1 = gtsam::Symbol('c', 0);
    gtsam::Key cut_key2 = gtsam::Symbol('c', 1);
    _values.insert(cut_key1, Vec2r(-2, 0.85));
    _values.insert(cut_key2, Vec2r(2, 0.45));

    auto cut_prior_noise = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(1e3, 1e3));
    _graph.addPrior(cut_key1, _values.at<Vec2r>(cut_key1), cut_prior_noise);
    _graph.addPrior(cut_key2, _values.at<Vec2r>(cut_key2), cut_prior_noise);

    // add factors for each node in the mesh
    const std::vector<Vec2r>& nodes = _mesh->initialNodes();
    const std::vector<std::vector<unsigned>>& adjacent_nodes = _mesh->adjacentNodes();

    auto model = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(0.01, 0.01));

    for (unsigned i = 0; i < nodes.size(); i++)
    {
        // don't add a force equilibrium factor if the node is fixed
        // internal force not 0 on Dirichlet boundary
        if (_is_node_fixed[i])
            continue;

        std::vector<gtsam::Key> keys;
        for (unsigned j = 0; j < adjacent_nodes[i].size(); j++)
        {
            keys.push_back(gtsam::Symbol('n', adjacent_nodes[i][j]));
        }

        keys.push_back(gtsam::Symbol('c', 0));
        keys.push_back(gtsam::Symbol('c', 1));

        auto factor = std::make_shared<NeoHookeanNodeForceFactor>(model, keys, i, _mesh, _external_forces[i]);
        _graph.add(factor);
        _node_force_factors.push_back(factor);
    }

    // add initial values
    for (unsigned i = 0; i < nodes.size(); i++)
    {
        gtsam::Key key = gtsam::Symbol('n', i);
        _values.insert(key, nodes[i]);
    }

    // add weak prior for all phantom nodes
    auto phantom_prior_noise = gtsam::noiseModel::Diagonal::Sigmas(Vec2r(1e3, 1e3));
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

    _solved_values = optimizer.optimize();
    // _solved_values.print("Final Result:\n");
}