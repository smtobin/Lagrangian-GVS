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
    unsigned n = 3;
    StrainBasisFunc strain_basis = [](Real s)
    {
        StrainBasisMat Phi(6, 3);
        Phi.col(0) = Vec6r(0, 0, 0, 1, 0, 0);
        Phi.col(1) = Vec6r(0, 0, 0, 0, 1, 0);
        Phi.col(2) = Vec6r(0, 0, 0, 0, 0, 1);
        return Phi;
    };
    
    // create tendons
    Tendon tendon1;
    tendon1.s_end = L/2;
    tendon1.tau = [](Real t) { return 0; };
    tendon1.r = [&r](Real s) { return Vec3r(0, r, 0); };
    tendon1.r_prime = [](Real s) { return Vec3r::Zero(); };

    Tendon tendon2;
    tendon2.s_end = L/2;
    tendon2.tau = [](Real t) { return 0; };
    tendon2.r = [&r](Real s) { return Vec3r(r, 0, 0); };
    tendon2.r_prime = [](Real s) { return Vec3r::Zero(); };

    Tendon tendon3;
    tendon3.s_end = L;
    tendon3.tau = [](Real t) { return 0; };
    tendon3.r = [&r](Real s) { return Vec3r(r, 0, 0); };
    tendon3.r_prime = [](Real s) { return Vec3r::Zero(); };

    std::vector<Tendon> tendons = {tendon1, tendon2, tendon3};

    // create desired trajecotry, gain matrices
    ControlTimeIntegrationParams params;
    params.desired_trajectory = [n](Real t) {
        VecXr q_qd_qdd = VecXr::Zero(3*n);
        q_qd_qdd(Eigen::seqN(0,3)) = Vec3r(0, 1, 0);
        return q_qd_qdd;
    };
    params.Lambda = 3*Mat3r::Identity();
    params.Kgain = 0.03*Mat3r::Identity();

    // create robot
    ContinuumRobot robot1(
        r,
        L,
        xi_star,
        E,
        nu,
        rho,
        strain_basis,
        tendons,
        n
    );

    Real h = 0.01;
    std::vector<VecXr> qs = robot1.simulateRobotControl(2000, h, params, true, 1e-8);  // with Christoffel C
    std::vector<Real> ts(qs.size());
    for (unsigned i = 0; i < ts.size(); i++)
        ts[i] = i*h;

    Visualization viz;
    viz.addGraphicsObject(&robot1, 30, qs, ts);
    viz.setup();
    viz.displayWindow();
    viz.interactorStart();
}