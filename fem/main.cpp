#include "common.hpp"
#include "mesh.hpp"
#include "solver.hpp"
#include "visualization.hpp"

#include <iostream>

int main()
{
    // arbitrary material parameters
    Real E = 100;
    Real nu = 0.4;
    Real lambda = E*nu / ( (1+nu)*(1-2*nu) );
    Real mu = E / (2*(1+nu));

    // create mesh
    unsigned elems_per_side = 5;
    Mesh mesh(1, elems_per_side, lambda, mu);
    unsigned topright = mesh.nodes.size()-1;

    // fix left edge
    for (unsigned i = 0; i < elems_per_side+1; i++)
    {
        mesh.setNodeFixed(i);
    }

    Mesh initial_mesh = mesh;

    // sensitivity analysis of top surface wrt cut parameters
    Vec2r cut_p1(-1.01, 0.9);
    Vec2r cut_p2(1.01, 0.9);
    Real eps = 1e-4;
    int noi = 35;
    Mat2r S = Mat2r::Zero();
    for (int d = 0; d < 2; d++)
    {
        Mesh test_meshp = mesh;
        Mesh test_meshm = mesh;
        Vec2r cut_p1p = cut_p1;
        Vec2r cut_p1m = cut_p1;
        cut_p1p(d) += eps;
        cut_p1m(d) -= eps;

        Cut cutp;
        cutp.p1 = cut_p1p;
        cutp.p2 = cut_p2;
        test_meshp.addCut(cutp);

        Solver solverp(&test_meshp);
        // apply force to top-right node
        solverp.setNodeExternalForce(topright, Vec2r(1,1));
        solverp.solve();

        Cut cutm;
        cutm.p1 = cut_p1m;
        cutm.p2 = cut_p2;
        test_meshm.addCut(cutm);
        Solver solverm(&test_meshm);
        // apply force to top-right node
        solverm.setNodeExternalForce(topright, Vec2r(1,1));
        solverm.solve();

        Vec2r col = (test_meshp.nodes[noi] - test_meshm.nodes[noi]) / (2*eps);
        S.col(d) = col;
    }
    std::cout << "S:\n" << S << std::endl;

    Cut cut;
    cut.p1 = cut_p1;
    cut.p2 = cut_p2;
    mesh.addCut(cut);

    // create solver
    Solver solver(&mesh);

    

    // apply force to top-right node
    solver.setNodeExternalForce(topright, Vec2r(0,1));

    solver.solve();

    for (unsigned i = 0; i < mesh.nodes.size(); i++)
    {
        std::cout << "Node " << i << ": " << mesh.nodes[i].transpose() << std::endl;
    }

    std::vector<const Mesh*> meshes = {&initial_mesh, &mesh};
    std::vector<std::string> mesh_names = {"Undeformed", "Deformed"};
    Visualization viz(meshes, mesh_names);
    viz.show();
}