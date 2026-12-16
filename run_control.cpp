#include "common.hpp"
#include "robot.hpp"
#include "visualization.hpp"

int main()
{
    // robot parameters
    Real r = 0.05;
    Real ri = 0.04;
    Real L = 1;
    Vec6r xi_star(0, 0, 1, 0, 0, 0);
    Real E = 0.1e6;
    Real nu = 0.3;
    Real rho = 1000;

    // create strain basis
    unsigned n = 3;
    StrainBasisFunc strain_basis = [L](Real s)
    {
        StrainBasisMat Phi(6, 3);
        if (s <= L/2)
        {
            Phi.col(0) = Vec6r(0, 0, 0, 1, 0, 0);
            Phi.col(1) = Vec6r(0, 0, 0, 0, 1, 0);
            Phi.col(2) = Vec6r(0, 0, 0, 0, 0, 0);
        }
        else
        {
            Phi.col(0) = Vec6r(0, 0, 0, 0, 0, 0);
            Phi.col(1) = Vec6r(0, 0, 0, 0, 0, 0);
            Phi.col(2) = Vec6r(0, 0, 0, 0, 1, 0);
        }
        return Phi;
    };
    std::vector<Real> strain_basis_discontinuities = {L/2};
    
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
        
        Real A = 6;
        Real w1 = 3;
        Real w2 = 4;
        Real w3 = 5;
        Vec3r e1(1,0,0);
        Vec3r e2(0,1,0);
        Vec3r e3(0,0,1);
        q_qd_qdd(Eigen::seqN(0,3)) = A*(std::sin(w1*t)*e1 + std::sin(w2*t)*e2 + std::sin(w3*t)*e3);
        q_qd_qdd(Eigen::seqN(3,3)) = A*(w1*std::cos(w1*t)*e1 + w2*std::cos(w2*t)*e2 + w3*std::cos(w3*t)*e3);
        q_qd_qdd(Eigen::seqN(6,3)) = -A*(w1*w1*std::sin(w1*t)*e1 + w2*w2*std::sin(w2*t)*e2 + w3*w3*std::sin(w3*t)*e3);
        return q_qd_qdd;
    };
    params.Lambda = 3*Mat3r::Identity();
    params.Kgain = 0.03*Mat3r::Identity();

    // create robot
    ContinuumRobot robot1(
        r,
        ri,
        L,
        xi_star,
        E,
        nu,
        rho,
        strain_basis,
        strain_basis_discontinuities,
        tendons,
        n
    );

    ContinuumRobot robot2 = robot1;

    Real h1 = 0.05;
    int num_steps = 100;
    std::vector<VecXr> qs_rk4 = robot1.simulateRobotControl_RK4(num_steps, h1, params);
    std::vector<VecXr> qs_imm = robot1.simulateRobotControl_IMM(num_steps, h1, params, 1e-4);

    for (unsigned i = 0; i < qs_rk4.size(); i++)
    {
        std::cout << "t=" << i*h1 << ", q_rk4=" << qs_rk4[i].transpose() << ", q_imm=" << qs_imm[i].transpose() << std::endl;
    }

    int red_factor = 100;
    Real h2 = h1/red_factor;
    std::vector<VecXr> qs_rk42 = robot1.simulateRobotControl_RK4(num_steps*red_factor, h2, params);

    for (unsigned i = 0; i < qs_rk4.size(); i++)
    {
        Real err_rk4 = (qs_rk4[i] - qs_rk42[red_factor*i]).norm();
        Real err_imm = (qs_imm[i] - qs_rk42[red_factor*i]).norm();
        std::cout << "t=" << i*h1 << ", err_rk4=" << err_rk4 << ", err_imm=" << err_imm << std::endl;
    }

    std::vector<Real> ts(qs_rk4.size());
    for (unsigned i = 0; i < ts.size(); i++)
        ts[i] = i*h1;

    Visualization viz;
    viz.addGraphicsObject(&robot1, 30, qs_rk4, ts);
    viz.setup();
    viz.displayWindow();
    viz.interactorStart();
}