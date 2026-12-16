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
    unsigned n = 18;
    StrainBasisFunc strain_basis = [](Real s)
    {
        StrainBasisMat Phi(6, 18);
        Phi.col(0)  = Vec6r(0, 0, 0, 1, 0, 0);
        Phi.col(1)  = Vec6r(0, 0, 0, 0, 1, 0);
        Phi.col(2)  = Vec6r(0, 0, 0, 0, 0, 1);
        Phi.col(3)  = Vec6r(1, 0, 0, 0, 0, 0);
        Phi.col(4)  = Vec6r(0, 1, 0, 0, 0, 0);
        Phi.col(5)  = Vec6r(0, 0, 1, 0, 0, 0);
        Phi.col(6)  = Vec6r(0, 0, 0, s, 0, 0);
        Phi.col(7)  = Vec6r(0, 0, 0, 0, s, 0);
        Phi.col(8)  = Vec6r(0, 0, 0, 0, 0, s);
        Phi.col(9)  = Vec6r(s, 0, 0, 0, 0, 0);
        Phi.col(10) = Vec6r(0, s, 0, 0, 0, 0);
        Phi.col(11) = Vec6r(0, 0, s, 0, 0, 0);
        Phi.col(12) = Vec6r(0, 0, 0, s*s, 0, 0);
        Phi.col(13) = Vec6r(0, 0, 0, 0, s*s, 0);
        Phi.col(14) = Vec6r(0, 0, 0, 0, 0, s*s);
        Phi.col(15) = Vec6r(s*s, 0, 0, 0, 0, 0);
        Phi.col(16) = Vec6r(0, s*s, 0, 0, 0, 0);
        Phi.col(17) = Vec6r(0, 0, s*s, 0, 0, 0);  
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
    int num_steps = 500;
    int rk4_red = 4;
    std::vector<VecXr> qs = robot1.simulateRobot_IMM(num_steps, h, false, 1e-4);  // without C
    std::vector<VecXr> qs_c = robot1.simulateRobot_IMM(num_steps, h, true, 1e-4); // with C
    std::vector<VecXr> qs_rk4 = robot1.simulateRobot_RK4(num_steps*rk4_red, h/rk4_red);  // with RK4

    std::vector<Real> ts_rk4(qs_rk4.size());
    for (unsigned i = 0; i < qs_rk4.size(); i++)
    {
        ts_rk4[i] = i*h/rk4_red;
    }

    std::vector<Real> ts(qs.size());
    for (unsigned i = 0; i < qs.size(); i++)
        ts[i] = i*h;

    for (unsigned i = 0; i < qs.size(); i++)
    {
        Real err = (qs[i] - qs_rk4[i*rk4_red]).norm();
        Real err_imm = (qs[i] - qs_c[i]).norm();
        std::cout << "q Err between IMM and RK4 " << i << ": " << err << ", between IMM w/ and w/out C: " << err_imm << std::endl;
    }


    Visualization viz;
    viz.addGraphicsObject(&robot1, 30, qs_rk4, ts_rk4, Vec3r(1,0,0));
    viz.addGraphicsObject(&robot1, 30, qs, ts, Vec3r(0,0,1));
    viz.setup();
    viz.displayWindow();
    viz.interactorStart();
}