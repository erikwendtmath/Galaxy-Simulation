#pragma once
#include <vector>
#include <memory>
#include "Body.hpp"
#include "QuadNode.hpp"
#include "SimConfig.hpp"

class QuadTree{
    public:
        QuadTree() = default;

        // build a new tree from a set of bodies
        void build(std::vector<Body>& bodies) {
            if(bodies.empty()) return;

            auto [cx,cy,half] = findBoundingSquare(bodies);
            root = std::make_unique<QuadNode>(cx,cy,half);

            for(auto& b: bodies){
                root -> insert(&b);
            }
        }

        // compute accelerations on all bodies
        void computeForces(std::vector<Body>& bodies, const SimConfig& cfg) const {
            if (!root) return;

            for (auto& b : bodies) {
                b.ax = b.ay = 0.0;          // reset acceleration
                root->computeForce(&b, cfg); // use Barnes-Hut force
            }
        }

        void clear() { root.reset();}

    // compute force from the quadtree --- this goes through QuadNode
    private:
        std::unique_ptr<QuadNode> root;

        struct Bounds { double cx, cy, half; };

    Bounds findBoundingSquare(const std::vector<Body>& bodies) {
        double minx = bodies[0].x;
        double maxx = bodies[0].x;
        double miny = bodies[0].y;
        double maxy = bodies[0].y;

        for (const auto& b : bodies) {
            minx = std::min(minx, b.x);
            maxx = std::max(maxx, b.x);
            miny = std::min(miny, b.y);
            maxy = std::max(maxy, b.y);
        }

        double cx = 0.5 * (minx + maxx);
        double cy = 0.5 * (miny + maxy);
        double half = 0.5 * std::max(maxx - minx, maxy - miny);
        half *= 1.001; // small padding

        return {cx, cy, half};
    }
};