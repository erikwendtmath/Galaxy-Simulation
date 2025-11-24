#pragma once

struct Body {
    double x,y;
    double vx = 0, vy = 0;
    double ax = 0, ay = 0;
    double m = 1.0; // default mass value

    Body() = default;
    
    Body(double _x=0, double _y=0, double _m=1.0): x(_x), y(_y), m(_m) {}
};