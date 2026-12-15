#include "common.hpp"
#include "robot.hpp"
#include "visualization.hpp"

int main()
{
    // robot parameters
    Real r = 0.1;
    Real L = 1;
    Vec6r xi_star(0, 0, 1, 0, 0, 0);
    Real E = 1e6;
    Real nu = 0.4;
    Real rho = 1000;

    // create strain basis
    unsigned n = 9;
    StrainBasisFunc strain_basis = [](Real s)
    {
        StrainBasisMat Phi(6, 9);
        Phi.col(0) = Vec6r(0, 0, 0, 1, 0, 0);
        Phi.col(1) = Vec6r(0, 0, 0, 0, 1, 0);
        Phi.col(2) = Vec6r(0, 0, 0, 0, 0, 1);
        Phi.col(3) = Vec6r(0, 0, 0, s, 0, 0);
        Phi.col(4) = Vec6r(0, 0, 0, 0, s, 0);
        Phi.col(5) = Vec6r(0, 0, 0, 0, 0, s);
        Phi.col(6) = Vec6r(0, 0, 0, s*s, 0, 0);
        Phi.col(7) = Vec6r(0, 0, 0, 0, s*s, 0);
        Phi.col(8) = Vec6r(0, 0, 0, 0, 0, s*s);
        return Phi;
    };
    
    // create tendons
    Tendon tendon1;
    tendon1.s_end = L/2;
    tendon1.tau = [](Real t) { return 1000; };
    tendon1.r = [&r](Real s) { return Vec3r(1.1*r, 0, 0); };
    tendon1.r_prime = [](Real s) { return Vec3r::Zero(); };

    Tendon tendon2;
    tendon2.s_end = L;
    tendon2.tau = [](Real t) { return 1000; };
    tendon2.r = [&r](Real s) { return Vec3r(0, -1.1*r, 0); };
    tendon2.r_prime = [](Real s) { return Vec3r::Zero(); };

    std::vector<Tendon> tendons = {tendon1, tendon2};

    // create robot
    ContinuumRobot robot1(
        r,
        0,
        L,
        xi_star,
        E,
        nu,
        rho,
        strain_basis,
        {},
        tendons,
        n
    );

    ContinuumRobot robot2 = robot1;

    Real h = 0.02;
    std::vector<VecXr> qs = robot1.simulateRobot(200, h, false, 1e-8);  // without C
    std::vector<Real> ts(qs.size());
    for (unsigned i = 0; i < ts.size(); i++)
        ts[i] = i*h;

    robot2.simulateRobot(200, h, true, 1e-8);   // with C

    Visualization viz;
    viz.addGraphicsObject(&robot1, 30, qs, ts);
    viz.setup();
    viz.displayWindow();
    viz.interactorStart();
}