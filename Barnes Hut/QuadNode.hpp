#pragma once
#include <memory>
#include <vector>
#include <array>
#include <cmath>
#include "Body.hpp"
#include "SimConfig.hpp"

class QuadNode {
public:
    //centers and half width
    double cx, cy, half;

    // children
    std::unique_ptr<QuadNode> NW = nullptr; 
    std::unique_ptr<QuadNode> NE = nullptr;
    std::unique_ptr<QuadNode> SW = nullptr;
    std::unique_ptr<QuadNode> SE = nullptr;
    
    double mass = 0.0; //mass for this node
    double comx = 0.0, comy =0.0; // center of mass for this node
    bool isLeaf = true; // leaf until proven otherwise

    // pointer to body (if node contains a body)
    Body* body = nullptr;

    QuadNode(double _cx, double _cy, double _half): cx(_cx), cy(_cy), half(_half) {}

    // Insert a body into the tree
    void insert(Body* b){
        // start by updating mass and COM of the node. This will be done at every insertion
        double oldmass = mass;
        mass += b->m;
        comx = (comx * oldmass + b->m * b->x) / mass;
        comy = (comy * oldmass + b->m * b->y) / mass;
        // if the node is an empty leaf with no body, store it
        if(isLeaf && body == nullptr){
            body = b;
            return;
        }

        // if it is a leaf and already contains a body, subdivide old body and child
        else if(isLeaf && body != nullptr){
            Body* old = body;
            body = nullptr; // body becomes internal
            isLeaf = false;
            subdivide();
            // insert new body and previous one into children
            insertIntoChild(old); 
            insertIntoChild(b);
        }

        // if this is an internal node, insert it into a child
        else{
            insertIntoChild(b);
        }
    }

    // compute the acceleration on b due to nodes in this subtree
    // this uses teh Barnes-Hut criterion, where theta is the opening angle threshold
    void computeForce(Body* b, const SimConfig& cfg) const{
        if(mass == 0) return; // massless node

        // if the node is a leaf:
        if(isLeaf){
            // if leaf contains the same body, skip
            if(body == nullptr || body == b){
                return;
            }
            // compute the direct force on the single body stored here
            double dx = comx - b -> x;
            double dy = comy - b -> y;
            double r2 = dx*dx + dy*dy + cfg.EPS*cfg.EPS; // softening term
            double invr = 1.0/sqrt(r2);
            double invr3 = invr*invr*invr;
            double f = cfg.G*mass*invr3;
            b->ax += f*dx;
            b->ay += f*dy;
            return;
        }

        // otherwise, internal node. decided whether it's a single mass or not
        double dx = comx - b->x;
        double dy = comy - b->y;
        double r = std::sqrt(dx*dx+dy*dy+cfg.EPS*cfg.EPS);
        
        // s is node size. if s/r < theta, use the node
        double s = half*2.0;

        if(s/r<cfg.theta){
            // use aggregate
            double r2 = r*r;
            double invr3 = 1.0/(r*r2);
            double f = cfg.G*mass*invr3;
            b->ax += f*dx;
            b->ay += f*dy;
        }
        else{ // descend into children
            if (NW) NW -> computeForce(b,cfg);
            if (NE) NE -> computeForce(b,cfg);
            if (SE) SE -> computeForce(b,cfg);
            if (SW) SW -> computeForce(b,cfg);
        }
        
    }

    // computer the mass distribution for the quad node. This is used as a check --- we incrementally update 
    // the mass and com in our quadtree creation
    void computeMassDistribution(){
        // do nothing if we are a leaf
        if(isLeaf){
            if(body){
                mass = body -> m;
                comx = body -> x;
                comy = body -> y;
            }
            else{ // set mass to 0. com's are not used, so we set them to the center of the node
                mass = 0.0;
                comx = cx;
                comy = cy;
            }
            return;
        }

        // recursive computation otherwise
        mass = 0.0;
        comx = comy = 0.0;

        auto accumulate = [&](const std::unique_ptr<QuadNode> &child){
            if(child){
                child -> computeMassDistribution();
                mass += child -> mass;
                comx += child -> mass * child -> comx;
                comy += child -> mass * child -> comy;
            }
        };

        accumulate(NW);
        accumulate(NE);
        accumulate(SW);
        accumulate(SE);

        if(mass>0.0){
            comx /= mass;
            comy /= mass;
        }
        else{ // in cases of no mass, com is the center of the node
            comx = cx;
            comy = cy;
        }
    }

    private:
    // subdivide into four children
    void subdivide() {
        double quarter = half/2;
        NW = std::make_unique<QuadNode>(cx - quarter, cy + quarter, quarter);
        NE = std::make_unique<QuadNode>(cx + quarter, cy + quarter, quarter);
        SW = std::make_unique<QuadNode>(cx - quarter, cy - quarter, quarter);
        SE = std::make_unique<QuadNode>(cx + quarter, cy - quarter, quarter);
    }

    // insert body into the appropriate child node
    void insertIntoChild(Body* b){
        if(b->x < cx){
            if(b->y < cy) SW -> insert(b);
            else NW -> insert(b);
        }
        else{
            if(b->y < cy) SE -> insert(b);
            else NE -> insert(b);
        }
    }

    // incremental mass update. This is for future, dynamic trees
    void updateFromChildren(){
        if(isLeaf){
            if(body){
                mass = body -> m;
                comx = body -> x;
                comy = body -> y;
            }
            else{ // no body means no mass
                mass = 0.0;
                comx = cx;
                comy = cy;
            }
            return;
        }

        // otherwise, we are working with an internal node
        mass = 0.0;
        comx = 0.0;
        comy = 0.0;

        auto add = [&](QuadNode* C){
            if(C && C -> mass > 0.0){
                mass += C-> mass;
                comx += C->mass * C -> comx;
                comy += C -> mass * C -> comy;
            }
        };

        add(NW.get());
        add(NE.get());
        add(SW.get());
        add(SE.get());

        if(mass > 0.0){
            comx /= mass;
            comy /= mass;
        }
        else{
            comx = cx;
            comy = cy;
        }
    }
};