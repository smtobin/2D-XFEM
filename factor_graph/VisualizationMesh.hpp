#pragma once

#include "common.hpp"
#include "mesh.hpp"

#include <gtsam/inference/Symbol.h>

#include <vector>

struct VisualizationMesh
{
    struct VertexSource { unsigned frag; Vec2r bary; };
    std::vector<TriangleElementFragment> frags;
    std::vector<VertexSource> sources;
    std::vector<std::vector<unsigned>> cells;   // vertex ids per fragment polygon

    void rebuildTopology(const Mesh& m, const gtsam::Values& values)
    {
        sources.clear(); frags.clear(); cells.clear();
        for (unsigned e = 0; e < m.elements().size(); e++)
        {
            std::vector<ElementFragmentAndAreaGradients> frags_w_grads = m._elementFragmentWithNode(0, e, values);
            for (const auto& frag_w_grads : frags_w_grads)
            {
                const auto& frag = frag_w_grads.frag;
                frags.push_back(frag);
                unsigned frag_idx = frags.size() - 1;

                std::vector<unsigned> ids;
                for (const Vec2r& b : frag.region_barys) {
                    ids.push_back(sources.size());
                    sources.push_back({frag_idx, b});
                }
                cells.push_back(ids);
            }
        }
    }

    void updatePositions(const Mesh& m, const gtsam::Values& values, std::vector<Vec2r>& out) const
    {
        out.resize(sources.size());
        for (unsigned i = 0; i < sources.size(); i++) 
        {
            const auto& s = sources[i];
            const auto& frag = frags[s.frag];
            Real N[3] = {1 - s.bary[0] - s.bary[1], s.bary[0], s.bary[1]};
            out[i] = N[0]*values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[0]))
                   + N[1]*values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[1]))
                   + N[2]*values.at<Vec2r>(gtsam::Symbol('n', frag.nodes[2]));
        }
    }
};