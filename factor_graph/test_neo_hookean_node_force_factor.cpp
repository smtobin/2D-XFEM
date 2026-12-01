#include <gtsam/nonlinear/factorTesting.h>
#include <gtsam/inference/Symbol.h>
#include <gtsam/nonlinear/NonlinearFactor.h>

#include "mesh.hpp"
#include "NeoHookeanNodeForceFactor.hpp"

void checkJacobians(
    const gtsam::NoiseModelFactor& factor,
    const gtsam::Values& values)
{
    gtsam::Vector residual = factor.unwhitenedError(values);

    std::vector<gtsam::Matrix> H;
    factor.unwhitenedError(values, H);

    const double eps = 1e-6;

    for (size_t k = 0; k < factor.keys().size(); ++k)
    {
        gtsam::Key key = factor.keys()[k];

        gtsam::Values valuesPlus = values;
        gtsam::Values valuesMinus = values;

        gtsam::Vector2 u = values.at<gtsam::Vector2>(key);

        for (int d = 0; d < 2; ++d)
        {
            gtsam::Vector2 up = u;
            gtsam::Vector2 um = u;

            up(d) += eps;
            um(d) -= eps;

            valuesPlus.update(key, up);
            valuesMinus.update(key, um);

            gtsam::Vector rp = factor.unwhitenedError(valuesPlus);
            gtsam::Vector rm = factor.unwhitenedError(valuesMinus);

            gtsam::Vector numericalColumn = (rp - rm) / (2.0 * eps);

            gtsam::Vector analyticalColumn = H[k].col(d);

            std::cout
                << "Key " << k
                << ", DOF " << d
                << ", numerical: " << numericalColumn.transpose()
                << ", analytical: " << analyticalColumn.transpose()
                << ", error: "
                << (numericalColumn - analyticalColumn).norm()
                << std::endl;
        }

        valuesPlus.update(key, u);
        valuesMinus.update(key, u);
    }
}

int main()
{
    // arbitrary material parameters
    Real E = 100;
    Real nu = 0.4;
    Real lambda = E*nu / ( (1+nu)*(1-2*nu) );
    Real mu = E / (2*(1+nu));

    unsigned elems_per_side = 3;
    Mesh mesh(1, elems_per_side, lambda, mu);

    const std::vector<Vec2r>& nodes = mesh.initialNodes();
    const std::vector<std::vector<unsigned>>& adjacent_nodes = mesh.adjacentNodes();

    gtsam::Values values;

    // add values for cut parameters
    gtsam::Key cut_key1 = gtsam::Symbol('c', 0);
    gtsam::Key cut_key2 = gtsam::Symbol('c', 1);
    values.insert(cut_key1, Vec2r(-2, 0.75));
    values.insert(cut_key2, Vec2r(2, 0.75));

    // add initial values
    for (unsigned i = 0; i < nodes.size(); i++)
    {
        gtsam::Key key = gtsam::Symbol('n', i);
        values.insert(key, nodes[i] + Vec2r::Random());
    }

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

        std::cout << "\n\n=== Node " << i << " ===" << std::endl;
        NeoHookeanNodeForceFactor factor(model, keys, i, &mesh, Vec2r::Zero());
        checkJacobians(factor, values);
    }
}