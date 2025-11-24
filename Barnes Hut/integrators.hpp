#include <vector>
#include "Body.hpp"
#include "SimConfig.hpp"
#include "QuadNode.hpp"
#include "QuadTree.hpp"

// Stormer Verlet Step
void stormerVerletStep(std::vector<Body>& bodies, std::vector<std::pair<double,double>>& prevPos, const SimConfig& cfg){
    // update position using old accelerations
    for (size_t i = 0; i < bodies.size(); ++i){
        double xnew = 2.0*bodies[i].x - prevPos[i].first + bodies[i].ax*cfg.dt*cfg.dt;
        double ynew = 2.0*bodies[i].y - prevPos[i].second + bodies[i].ay*cfg.dt*cfg.dt;
        prevPos[i] = {bodies[i].x, bodies[i].y};
        bodies[i].x = xnew;
        bodies[i].y = ynew;
    }

    // rebuild quadtree and compute new accelerations
    QuadTree tree;
    tree.build(bodies);

    // compute new accelerations
    for(auto &b : bodies){
        b.ax = b.ay = 0; // first set accelerations to 0
    }
    tree.computeForces(bodies,cfg);
}

// velocity Verlet step
void velocityVerletStep(std::vector<Body>& bodies, const SimConfig& cfg){
    double dt = cfg.dt;
     // half-step velocity update
    for (auto &b : bodies) {
        b.vx += 0.5 * b.ax * dt;
        b.vy += 0.5 * b.ay * dt;
    }

    // position update 
    for (auto &b : bodies) {
        b.x += b.vx * dt;
        b.y += b.vy * dt;
    }

    // rebuild quadtree and compute new accelerations
    QuadTree tree;
    tree.build(bodies);

    for (auto &b : bodies){
        b.ax = b.ay = 0.0;
    }
    tree.computeForces(bodies,cfg);

    // complete velocity update
    for (auto &b : bodies) {
        b.vx += 0.5 * b.ax * dt;
        b.vy += 0.5 * b.ay * dt;
    }
}