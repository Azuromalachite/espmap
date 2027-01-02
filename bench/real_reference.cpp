// Independent fixed-mesh reference. Native binary input from real_mesh.py only.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>

struct Point { double x, y, z, value; };
static_assert(sizeof(Point) == 4 * sizeof(double), "point layout");
constexpr int capacity = 64;
Point centers[capacity];
double radii[capacity], areas[capacity], moments[capacity];

Point mid(Point a, Point b) {
    return {(a.x+b.x)/2, (a.y+b.y)/2, (a.z+b.z)/2, (a.value+b.value)/2};
}

double distance(Point a, Point b) {
    double x=a.x-b.x, y=a.y-b.y, z=a.z-b.z;
    return std::sqrt(x*x+y*y+z*z);
}

void visit(Point a, Point b, Point c, double area, int depth, const int *ids, int count) {
    Point p{(a.x+b.x+c.x)/3, (a.y+b.y+c.y)/3, (a.z+b.z+c.z)/3,
            (a.value+b.value+c.value)/3};
    double reach = std::max({distance(a,p),distance(b,p),distance(c,p)});
    double best = std::numeric_limits<double>::infinity(), scores[capacity];
    int winner = ids[0], keep[capacity], n = 0;
    for (int i=0; i<count; ++i) {
        int j = ids[i];
        scores[i] = distance(p,centers[j])/radii[j];
        if (scores[i] < best) {
            winner = j;
            best = scores[i];
        }
    }
    // Reverse triangle inequality: discard only atoms unable to win anywhere.
    if (depth > 0) {
        for (int i=0; i<count; ++i) {
            int j = ids[i];
            if (scores[i]-reach/radii[j] <= best+reach/radii[winner]+1e-12)
                keep[n++] = j;
        }
    }
    if (n <= 1) {
        areas[winner] += area;
        moments[winner] += area*p.value;
        return;
    }
    Point u=mid(a,b), v=mid(b,c), w=mid(c,a);
    visit(a,u,w,area/4,depth-1,keep,n);
    visit(u,b,v,area/4,depth-1,keep,n);
    visit(w,v,c,area/4,depth-1,keep,n);
    visit(u,v,w,area/4,depth-1,keep,n);
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    std::ifstream in(argv[1], std::ios::binary);
    int atoms, faces, depth, ids[capacity];
    if (!(in >> atoms >> faces >> depth) || in.get() != '\n' ||
        atoms < 1 || atoms > capacity || faces < 1 || depth < 0 || depth > 8) return 2;
    if (!in.read(reinterpret_cast<char*>(centers), atoms*sizeof(Point)) ||
        !in.read(reinterpret_cast<char*>(radii), atoms*sizeof(double))) return 2;
    auto finite_point = [](const Point& p) {
        return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z) && std::isfinite(p.value);
    };
    for (int i=0; i<atoms; ++i) {
        if (!finite_point(centers[i]) || !std::isfinite(radii[i]) || !(radii[i] > 0)) return 2;
        ids[i] = i;
    }
    for (int i=0; i<faces; ++i) {
        Point t[3];
        double area;
        if (!in.read(reinterpret_cast<char*>(t), sizeof t) ||
            !in.read(reinterpret_cast<char*>(&area), sizeof area) ||
            !finite_point(t[0]) || !finite_point(t[1]) || !finite_point(t[2]) ||
            !std::isfinite(area) || !(area >= 0)) return 2;
        visit(t[0],t[1],t[2],area,depth,ids,atoms);
    }
    if (in.peek() != EOF) return 2;
    std::cout << std::setprecision(17);
    for (int i=0; i<atoms; ++i) std::cout << areas[i] << ' ' << moments[i] << '\n';
}
