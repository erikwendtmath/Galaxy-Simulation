// basic configuration for the sim
#pragma once

struct SimConfig{
    // use compile-time constants to prevent accidental modification
    static constexpr double DEFAULT_G = 0.1;
    static constexpr double DEFAULT_EPS = 1e-3;
    static constexpr double DEFAULT_THETA = 0.5;
    static constexpr double DEFAULT_DT = 0.01;
    static constexpr int DEFAULT_STEPS = 300;

    double G = DEFAULT_G; // gravitational constant
    double EPS = DEFAULT_EPS;
    double theta = DEFAULT_THETA; // theta value
    double dt = DEFAULT_DT; // time step
    int steps = DEFAULT_STEPS;
};