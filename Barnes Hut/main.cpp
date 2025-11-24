// this is the main program for our Stormer-Verlet schema
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>

#include "Body.hpp"
#include "SimConfig.hpp"
#include "QuadTree.hpp"
#include "initial_conditions.hpp"
#include "integrators.hpp" 


// The header files consist of the following:
// Body - contains information about our point particles
// QuadNode - an implementation of quadnodes with capacity 1 that contain the bodies.
// * For structure and physics
// SimConfig - configuration for the simulation (gravitational constants, theta params, etc)
// Quadtree - tree structure built and rebuilt at each time step
// * life cycle and orchestration of the sim
// integrators - geometric integrators used in the sim
// initial_conditions - ICs for the simulation

int main(){

    // choose ICs
    // std::vector<Body> bodies = randomBlob(4000, 0.0, 0.0, 40, 0.2);
    std::vector<Body> bodies = fourMassSystem(8000, 10, 0.01, 0.5, 1e4);
    // set config
    SimConfig cfg;

    // create output file 
    std::ofstream fout("4mass_vel_verlet.csv");
    fout << "t,id,x,y\n";

    // simulation loop
    for(int t = 0; t <cfg.steps; ++t){
        velocityVerletStep(bodies, cfg);
        // save the predicted values
        for (int i = 0; i < (int)bodies.size(); ++i) {
            fout << t*cfg.dt << "," << i << "," << bodies[i].x << "," << bodies[i].y << "\n";
        }
    }
    fout.close();
    return 0;
}