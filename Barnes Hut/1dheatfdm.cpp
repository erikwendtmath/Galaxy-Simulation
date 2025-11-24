// this file solves a 1d heat equation using finite difference methods.
/* The specific equation we are solving is
u_t = alpha u_xx, x in [0,1] , t > 0
with standard boundary conditions
u(0,t) = u(1,t) = 1
and IC
u(x,0) = cos(pi x) 
*/

#include <iostream>
#include <vector>
#define _USE_MATH_DEFINES
#include <cmath>
#include <fstream>

int main(){
    // Initial Parameters
    double L = 1.0; // length of rod
    double T = 2.0; // amount of time
    int Nx = 100; // spatial points
    int Nt = 1000; // time steps
    double alpha = 0.01; // diffusion coefficient

    double h = L/(Nx-1); // mesh size
    double dt = T / Nt; // time step
    double r = alpha*dt / (h*h); // stability parameter

    // Initialize grid
    std::vector<double> x(Nx); // space
    
    for(int i = 0; i <Nx; ++i){
        x[i] = i*h; // equal grid spacing
    }

    // Initialize solution matrix (only want to do this for an animated version)
    double u[Nt+1][Nx];
    // std::vector<std::vector<double>> u(Nt+1, std::vector<double>(Nx,0.0));

    // IC
    for (int i=0; i<Nx;++i){
        u[0][i] = std::cos(99*M_PI/2 * x[i]);
        // u[0][i] = 1 - x[i];
        // u[0][i] = std::sin(M_PI * x[i]);
    }

    // time stepping
    for (int t=0;t<Nt;++t){
        // FDM update on all grid points. Here, we use center differences
        for(int i=1;i<Nx-1;++i){
            u[t+1][i] = u[t][i]+r*(u[t][i-1]-2*u[t][i]+u[t][i+1]);
        }

        // BCs
        // u[t+1][0] = 1-t*dt;
        // u[t+1][Nx-1] = 0.5*t*dt;
        u[t+1][0] = 1;
        u[t+1][Nx-1] = 0;
    }

    // Now write the matrix to a file
    // Write matrix: rows = space index, columns = time index
    std::ofstream fout("heat_matrix.dat");
    if (!fout.is_open()) {
        std::cerr << "Error: could not open heat_matrix.dat for writing\n";
        return 1;
    }

    for (int t = 0; t < Nt; ++t) {
        for (int x = 0; x < Nx; ++x) {  // include final time step
            fout << u[t][x] << " ";
        }
        fout << "\n";  // newline after each spatial point
    }
    fout.close();

    std::cout << "Matrix solution written to heat_matrix.dat\n";

    return 0;
}