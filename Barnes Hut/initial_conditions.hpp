#pragma once
#define _USE_MATH_DEFINES
#include <cmath>
#include <vector>
#include <random>
#include <fstream>
#include "Body.hpp"

//  Random blob of N bodies
std::vector<Body> randomBlob(int N, double x0, double y0, double spread, double mass) {
    std::mt19937_64 rng(12345);
    std::uniform_real_distribution<double> unif(-spread, spread);

    std::vector<Body> bodies;
    bodies.reserve(N);

    for (int i = 0; i < N; ++i) {
        double x = x0 + unif(rng);
        double y = y0 + unif(rng);
        bodies.emplace_back(x, y, mass);
    }
    return bodies;
}

//  Two large masses + a cloud
std::vector<Body> twoMassSystem() {
    std::vector<Body> bodies = randomBlob(2000, 20, 40, 20.0, 0.1);

    bodies.emplace_back(0, 0, 1e4);
    bodies.emplace_back(30, 20, 1e4);
    bodies.back().vy = -10;

    return bodies;
}

// Four large masses surrounding a smaller cloud
std::vector<Body> fourMassSystem(int N, double r, double min_mass, double max_mass, double big_mass) {

    std::vector<Body> bodies; // initialize bodies
    int numbodies = 0;
    std::mt19937_64 rng(1234);

    std::uniform_real_distribution<double> unif_mass(min_mass, max_mass); // random mass
    std::uniform_real_distribution<double> unif0r(5.0,r); // random radius
    std::uniform_real_distribution<double> unif_angle(0.0,2.0*M_PI);
    for(int i = 0; i < N; i++){
        double angle = unif_angle(rng);
        double norm = unif0r(rng);
        double x = std::cos(angle)*norm;
        double y = std::sin(angle)*norm;
        double m = unif_mass(rng);
        bodies.emplace_back(x,y,m);
    }

    // now we want the big masses. these start orbiting
    bodies.emplace_back(1.5*r,0.0,big_mass);
    bodies.back().vy = 10.0; // not sure how to chose good initial velocities
    bodies.emplace_back(0.0,1.5*r,big_mass);
    bodies.back().vx = -10.0;
    bodies.emplace_back(-1.5*r,0.0,big_mass);
    bodies.back().vy = -10.0;
    bodies.emplace_back(0.0,-1.5*r,big_mass);
    bodies.back().vx = 10.0;
    // bodies.emplace_back(0.0,0.0,4*big_mass);
    return bodies;
}

//  Load bodies from a csv file
std::vector<Body> loadFromCSV(const std::string &filename) {
    std::ifstream fin(filename);
    std::vector<Body> bodies;
    double x,y,m;

    while (fin >> x >> y >> m) {
        bodies.emplace_back(x,y,m);
    }
    return bodies;
}

//  Load bodies from the logo file and add two point masses
std::vector<Body> logoCSV2Mass(const std::string &filename) {
    std::ifstream fin(filename);
    std::vector<Body> bodies;
    double x,y,m;

    while (fin >> x >> y >> m) {
        bodies.emplace_back(x,y,m);
    }

    bodies.emplace_back(0,0.2,4);
    bodies.back().vx = 0.25;
    bodies.emplace_back(1.5,0.6,4);
    bodies.back().vx=-0.25;
    return bodies;
}