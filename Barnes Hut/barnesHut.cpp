// a 2d barnes-hut simulation. I am using this as a precursor to multipole methods
#include <iostream>
#include <vector>
#include <memory>
#include <array>
#include <cmath>
#include <random>
#include <algorithm>
#include <fstream>
using namespace std;

const double G = 1.0; // gravitational constant
const double EPS = 1e-3; // epsilon value

struct Body {
    double x,y;
    double vx = 0, vy = 0;
    double ax = 0, ay = 0;
    double m;
    Body(double _x=0, double _y=0, double _m=1.0): x(_x), y(_y), m(_m) {}
};

struct QuadNode {
    double cx, cy, half;

    double mass = 0.0; //mass for this node
    double comx = 0.0, comy =0.0; // center of mass for this node

    // a leaf which contains either a single body pointer or an internal node with children != nullptr
    Body* body = nullptr;
    array<unique_ptr<QuadNode>,4> children; // grid subdivision

    QuadNode(double _cx, double _cy, double _half): cx(_cx), cy(_cy), half(_half) {}

    bool isLeaf() const{
        return !children[0] && !children[1] && !children[2] && !children[3];
    }

    // which child is (x,y) in?
    int quadrant(double x, double y) const{
        bool right = (x >= cx);
        bool up = (y >= cy);
        // order: 0 = NW, 1 = NE, 2 = SW, 3 = SE
        if(!right && up) return 0;
        if(right && up) return 1;
        if(!right && !up) return 2;
        if(right && !up) return 3;
        return 0;
    }

    // subregion for child center
    void childCenter(int idx, double &nx, double &ny) const{
        double h = half/2.0;
        switch(idx){
            case 0: nx = cx - h; ny = cy + h; break; // NW
            case 1: nx = cx + h; ny = cy + h; break; // NE
            case 2: nx = cx - h; ny = cy - h; break; // SW
            case 3: nx = cx + h; ny = cy - h; break; // SE
        }
    }

    // Insert a body into the tree
    void insert(Body* b){
        // if the node is an empty leaf with no body, store it
        if(isLeaf() && body == nullptr){
            body = b;
            return;
        }

        // if it is a leaf and already contains a body, subdivide old body and child
        if(isLeaf() && body != nullptr){
            Body* old = body;
            body = nullptr; // becomes internal
            // create children
            for(int i = 0; i<4;i++){
                double nx, ny;
                childCenter(i,nx,ny);
                children[i] = make_unique<QuadNode>(nx,ny,half/2.0);
            }

            // re-insert old body into the appropriate child
            int q_old = quadrant(old -> x, old -> y);
            children[q_old]->insert(old);
            int q_new = quadrant(b->x,b->y);
            children[q_new]->insert(b);
            return;
        }

        // if internal node, forward insert to the right of child
        if(!isLeaf()){
            int q = quadrant(b->x,b->y);
            if(!children[q]){
                double nx, ny;
                childCenter(q,nx,ny);
                children[q] = make_unique<QuadNode>(nx,ny,half/2.0);
            }
            children[q]->insert(b);
        }
    }

    void computeMassDistribution(){
        mass = 0.0;
        comx = comy = 0.0;
        if(isLeaf()){
            if(body){
                mass = body -> m;
                comx = body -> x;
                comy = body -> y;
            }
            return;
        }

        for(int i = 0; i < 4; ++i){
            if(children[i]){
                children[i] -> computeMassDistribution();
                if(children[i]->mass>0){
                    double mchild = children[i] -> mass;
                    mass += mchild;
                    comx += children[i] -> comx*mchild;
                    comy += children[i] -> comy*mchild;
                }
            }
        }

        if(mass>0){
            comx /= mass;
            comy /= mass;
        }
    }

    // compute the acceleration on b due to nodes in this subtree
    // this uses teh Barnes-Hut criterion, where theta is the opening angle threshold
    void computeForce(Body* b, double theta) const{
        if(mass == 0) return; // empty node

        // if the node is a leaf:
        if(isLeaf()){
            // if leaf contains the same body, skip
            if(body == nullptr || body == b){
                return;
            }
            // compute the direct force from the single body stored here
            double dx = comx - b -> x;
            double dy = comy - b -> y;
            double r2 = dx*dx + dy*dy + EPS*EPS;
            double invr = 1.0/sqrt(r2);
            double invr3 = invr*invr*invr;
            double f = G*mass*invr3;
            b->ax += f*dx;
            b->ay += f*dy;
            return;
        }

        // otherwise, internal node. decided whether it's a single mass or not
        double dx = comx - b->x;
        double dy = comy - b->y;
        double r = sqrt(dx*dx+dy*dy+EPS*EPS);
        
        // s is node size. if s/r < theta, use the node
        double s = half*2.0;

        if(s/r<theta){
            // use aggregate
            double r2 = dx*dx+dy*dy+EPS*EPS;
            double invr3 = 1.0/(sqrt(r2)*r2);
            double f = G*mass*invr3;
            b->ax += f*dx;
            b->ay += f*dy;
        }
        else{ //recurse to children
            for(int i = 0; i<4;++i){
                if(children[i]) children[i] -> computeForce(b,theta);
            }
        }
    }

    // utility to collect save tree data
    void collectTreeData(vector<array<double,4>>& boxes) const{
        // each box has a center, a value half = width/2 = height/2, and a mass
        boxes.push_back({cx,cy,half,mass});
        for(int i=0; i <4; i++){
            if(children[i]){
                children[i] -> collectTreeData(boxes);
            }
        }
    }

    // collect center of mass for boxes 
    void collectCOM(vector<array<double, 3>>& coms) const {
        if (mass > 0)
            coms.push_back({comx, comy, mass});
        for (int i = 0; i < 4; ++i) {
            if (children[i]) children[i]->collectCOM(coms);
    }
}

};

// Utility to find bounding squares
void findBoundingSquare(const vector<Body>& bodies, double &cx, double &cy, double &half){
    if(bodies.empty()){cx=cy=0;half=1;return;}
    double xmin = bodies[0].x, xmax = bodies[0].x;
    double ymin = bodies[0].y, ymax = bodies[0].y;

    for(const auto &b: bodies){
        xmin = min(xmin,b.x);
        xmax = max(xmax,b.x);
        ymin = min(ymin,b.y);
        ymax = max(ymax, b.y);
    }

    // get centers
    cx = 0.5*(xmin+xmax);
    cy = 0.5*(ymin+ymax);
    double dx = xmax-xmin;
    double dy = ymax - ymin;
    double side = max(dx,dy);
    half = 0.5*max(side,1e-6); // avoid zero half
    // add small padding
    half *= 1.1;
}

// Stormer Verlet Step
void stormerVerletStep(vector<Body>& bodies, vector<pair<double,double>>& prevPos, double theta, double dt){
    // update position
    for (size_t i = 0; i < bodies.size(); ++i){
        double xnew = 2.0*bodies[i].x - prevPos[i].first + bodies[i].ax*dt*dt;
        double ynew = 2.0*bodies[i].y - prevPos[i].second + bodies[i].ay*dt*dt;
        prevPos[i] = {bodies[i].x, bodies[i].y};
        bodies[i].x = xnew;
        bodies[i].y = ynew;
    }

    // rebuild quadtree and compute new accelerations
    double cx, cy, half;
    findBoundingSquare(bodies, cx, cy, half);
    auto root = make_unique<QuadNode>(cx, cy, half);
    for (auto &b : bodies) root->insert(&b);
    root->computeMassDistribution();

    for (auto &b : bodies) {
        b.ax = b.ay = 0.0;
        root->computeForce(&b, theta);
    }
}

// velocity Verlet step
void velocityVerletStep(vector<Body>& bodies, double theta, double dt){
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
    double cx, cy, half;
    findBoundingSquare(bodies, cx, cy, half);
    auto root = make_unique<QuadNode>(cx, cy, half);
    for (auto &b : bodies) root->insert(&b);
    root->computeMassDistribution();

    for (auto &b : bodies) {
        b.ax = b.ay = 0.0;
        root->computeForce(&b, theta);
    }

    // complete velocity update
    for (auto &b : bodies) {
        b.vx += 0.5 * b.ax * dt;
        b.vy += 0.5 * b.ay * dt;
    }
}

// now we test this
int main() {
    // random points in a disk
    int N = 2000;          // number of bodies
    double theta = 0.1;    // opening angle
    double massPerBody = 0.1;
    mt19937_64 rng(123456);
    uniform_real_distribution<double> unif(-20.0,20.0);
    vector<Body> bodies;
    bodies.reserve(N+2);
    for (int i = 0; i < N; ++i) {
        double x = unif(rng)+20;
        double y = unif(rng)+40;
        // optionally concentrate near center: (x,y) inside unit square for demo
        bodies.emplace_back(x, y, massPerBody);
        // initialize velocity normal unit counterclockwise to position of particle
        bodies.back().vx = -20;
        bodies.back().vy = 0;
    }

    // add one big mass
    double x = 0;
    double y = 0;
    bodies.emplace_back(x,y,1e4);

    // and another one
    double bx = 30;
    double by = 20;
    bodies.emplace_back(bx,by,1e4);
    bodies.back().vy = -10;

    // Initial force computation
    double cx, cy, half;
    findBoundingSquare(bodies, cx, cy, half);
    auto root = make_unique<QuadNode>(cx, cy, half);
    // insert pointers for all bodies
    for (auto& b : bodies) root->insert(&b);
    // compute mass distribution
    root->computeMassDistribution();
    // initial accelerations 
    for (auto& b: bodies) {
        b.ax = b.ay = 0.0;
        root -> computeForce(&b,theta);
    }

    // save initial bodies
    vector<Body> initial_bodies = bodies; // deep copy of initial bodies object

    // Simulation parameters
    double dt = 0.005;
    int steps = 1200;   // number of time steps
    // -------------------------- stormer verlet implementation ---------------------------------------------
    // Create output file for animation using basic stormer verlet
    ofstream fout("stormer_verlet_trajectory.csv");
    fout << "t,id,x,y\n";

    // start by initializing previous positions using a first-order Euler step
    vector<pair<double,double>> prevPos(bodies.size());
    for (size_t i = 0; i < bodies.size(); ++i) {
        prevPos[i].first  = bodies[i].x - bodies[i].vx * dt + 0.5 * bodies[i].ax * dt * dt;
        prevPos[i].second = bodies[i].y - bodies[i].vy * dt + 0.5 * bodies[i].ay * dt * dt;
    }

    // time integration
    for (int step = 0; step < steps; ++step) {
        double t = step * dt;

        stormerVerletStep(bodies, prevPos, theta, dt);
        // record data
        for (int i = 0; i < (int)bodies.size(); ++i) {
            fout << t << "," << i << "," << bodies[i].x << "," << bodies[i].y << "\n";
        }

        // (Optional) print progress
        if (step % 10 == 0)
            cout << "Step " << step << "/" << steps << " completed.\n";
    }

    fout.close();
    cout << "Trajectory saved to stormer_verlet_trajectory.csv\n";

    // ------------------------- velocity verlet implementation ------------------------------------
    // Create output file for velocity verlet animation
    bodies = initial_bodies;
    fout.open("velocity_verlet_trajectory.csv");
    fout << "t,id,x,y\n";

    // time integration
    for (int step = 0; step < steps; ++step) {
        double t = step * dt;

        velocityVerletStep(bodies, theta, dt);
        // record data
        for (int i = 0; i < (int)bodies.size(); ++i) {
            fout << t << "," << i << "," << bodies[i].x << "," << bodies[i].y << "\n";
        }

        // (Optional) print progress
        if (step % 10 == 0)
            cout << "Step " << step << "/" << steps << " completed.\n";
    }

    fout.close();
    cout << "Trajectory saved to velocity_verlet_trajectory.csv\n";


    return 0;
}