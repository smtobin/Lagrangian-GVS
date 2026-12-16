#pragma once

#include "common.hpp"
#include "math.hpp"
#include "state.hpp"

#include <chrono>

/////////////////////////////////////////////////////////////////////////////////////

struct ImplicitMidpointOutput
{
    unsigned n;                         // number of states in q and qdot
    VecXr q;                            // converged generalized coordinates
    VecXr qdot;                         // converged generalized coordinates time derivative
    Real t;                             // current time
    ContinuumRobotState tip_state;      // converged integrated quantities at the tip
    unsigned iter_to_convergence;       // iterations required to converge
};

struct ImplicitMidpointOutputChristoffel
{
    unsigned n;                                 // number of states in q and qdot
    VecXr q;                                    // converged generalized coordinates
    VecXr qdot;                                 // converged generalized coordinates derivative
    Real t;                                     // current time
    ContinuumRobotStateChristoffel tip_state;   // converged integrated quantities at the tip
    unsigned iter_to_convergence;               // iterations required to converge
};

/////////////////////////////////////////////////////////////////////////////////////

struct IntegrationParams
{
    Real t;         // current time
    VecXr q;        // current generalized coordinates
    VecXr qdot;     // current generalized coordinate time derivatives
};

struct ControlTimeIntegrationParams
{
    std::function<VecXr(Real)> desired_trajectory;  // function that returns the desired joint-space trajectory. Returns (q_des, qd_des, qdd_des) in one vector, (3Nx1)
    MatXr Lambda;   // SPD gain matrix
    MatXr Kgain;    // SPD gain matrix
};


/////////////////////////////////////////////////////////////////////////////////////

struct Tendon
{
    Real s_end;                             // tendon attachment point
    std::function<Vec3r(Real)> r;           // evaluates r(s) where r = [x, y, 0], attachment point in the cross-section
    std::function<Vec3r(Real)> r_prime;     // evaluates r'(s)
    std::function<Real(Real)> tau;          // evaluates tau(t), the tendon tension at time t
};


/////////////////////////////////////////////////////////////////////////////////////

struct ContinuumRobot
{
    /** Geometric properties */
    Real _r;        // outer radius
    Real _ri;       // inner radius of tube (=0 if not a tube)
    Real _L;        // length
    Real _area;     // cross-sectional area
    Real _Ixx;      // second moment of area, x component
    Real _Iyy;      // second moment of area, y component
    Real _Izz;      // second moment of area, z component
    Vec6r _xi_star; // rest-state strain

    /** Material properties */
    Real _E;
    Real _nu;
    Real _G;
    Real _rho;

    /** Acceleration due to gravity */
    Vec3r _a_grav;

    /** Digaonal (body frame) mass matrix */
    Mat6r _Md;
    
    /** Diagonal (body frame) stiffness matrix */
    Mat6r _Kd;

    /** Represents the strain basis functions
     * Can be evaluated at a given s to obtain the Phi matrix
     */
    StrainBasisFunc _strain_basis;

    /** Number of states */
    unsigned _n;

    /** Generalized coordinates and their time derivatives */
    VecXr _q;
    VecXr _qdot;

    /** Stiffness matrix - constant, integrated once at the beginning. */
    MatXr _K;

    /** Tendons actuating the robot */
    std::vector<Tendon> _tendons;

    /** Pre-computed things for integration along length of robot. */
    ContinuumRobotState _state0;
    ContinuumRobotStateChristoffel _state0_C;
    ContinuumRobotStateControlChristoffel _state0_control;
    std::vector<Real> _s_ips;
    std::vector<unsigned> _s_ip_discontinuity_indices;

public:
    ContinuumRobot(
        Real r, Real ri, Real L, const Vec6r& xi_star,
        Real E, Real nu, Real rho,
        StrainBasisFunc strain_basis, const std::vector<Real>& strain_basis_discontinuities,
        const std::vector<Tendon>& tendons, unsigned n)
        : _r(r)
        , _ri(ri)
        , _L(L)
        , _area(M_PI*(r*r - ri*ri))
        , _Ixx(M_PI*(r*r*r*r - ri*ri*ri*ri)/4.0)
        , _Iyy(_Ixx)
        , _Izz(2*_Ixx)
        , _xi_star(xi_star)
        , _E(E)
        , _nu(nu)
        , _G(E/(2.0*(1.0+nu)))
        , _rho(rho)
        , _a_grav(0, 0, 0)
        , _strain_basis(strain_basis)
        , _tendons(tendons)
        , _n(n)
        , _state0(n)
        , _state0_C(n)
        , _state0_control(n, tendons.size())
    {
        // initialize diagonal mass matrix
        _Md = Mat6r::Zero();
        _Md.diagonal() = Vec6r( _area*_rho, _area*_rho, _area*_rho, _rho*_Ixx, _rho*_Iyy, _rho*_Izz);

        _Kd = Mat6r::Zero();
        _Kd.diagonal() = Vec6r( _area*_G, _area*_G, _area*_E, _Ixx*_E, _Iyy*_E, _Izz*_G);

        // initialize generalized coordinates and their derivatives
        _q = VecXr::Zero(_n);
        _qdot = VecXr::Zero(_n);

        // initialize integration points, accounting for discontinuities
        std::vector<Real> boundaries = {0.0};
        boundaries.insert(boundaries.end(), strain_basis_discontinuities.begin(), strain_basis_discontinuities.end());
        boundaries.push_back(_L);
        // sort boundaries
        std::sort(boundaries.begin(), boundaries.end());

        // generate integration points and discontinuity boundaries
        _s_ips.clear();
        unsigned N = 20; // number of intervals per smooth segment
        for (unsigned j = 0; j < boundaries.size() - 1; j++)
        {
            Real s_start = boundaries[j];
            Real s_end = boundaries[j+1];

            for (unsigned i = 0; i <= N; ++i)
            {
                // avoid duplicating boundary points
                if (j > 0 && i == 0)
                    continue;

                Real s = s_start + Real(i) / Real(N) * (s_end - s_start);
                _s_ips.push_back(s);
            }

            if (j != boundaries.size() - 2)
                _s_ip_discontinuity_indices.push_back(_s_ips.size()-1);
        }


        // compute the stiffness matrix
        std::vector<MatXr> output = Math::RK4<MatXr>(MatXr::Zero(n,n), _s_ips, 
            [&](Real s, const MatXr& Kcur) {
                StrainBasisMat Phi = _strain_basis(s);
                MatXr Kp = Phi.transpose() * _Kd * Phi;
                return Kp;
            }, _s_ip_discontinuity_indices);
        _K = output.back();
    }

    std::vector<Mat4r> integratePoseAlongLength(const std::vector<Real>& s, const VecXr& q)
    {
        return Math::RK4<Mat4r>(Mat4r::Identity(), s, [&](Real s, const Mat4r& Tcur) {
            StrainBasisMat Phi = _strain_basis(s);
            Vec6r xi = Phi*q + _xi_star;
            Mat4r Tp = Tcur * Math::se3_hat(xi);
            return Tp;
        }, _s_ip_discontinuity_indices);
    }

    ContinuumRobotState dynamicsODE(Real s, const ContinuumRobotState& state, const IntegrationParams& params)
    {
        VecXr q = params.q;
        VecXr qdot = params.qdot;
        Real t = params.t;

        StrainBasisMat Phi = _strain_basis(s);
        Vec6r xi = Phi*q + _xi_star;
        Vec6r xidot = Phi*qdot;
        Mat6r adxi = Math::se3_ad(xi);
        Vec6r V = state.J*qdot;
        Mat6r adV = Math::se3_ad(V);

        Mat3r R = state.T.block<3,3>(0,0);
        Vec6r wb = Vec6r::Zero();
        wb.head<3>() = R.transpose() * _a_grav * _rho * _area;

        Mat4r Tp = state.T * Math::se3_hat(xi);
        StrainBasisMat Jp = Phi - adxi*state.J;
        MatXr Mp = state.J.transpose() * _Md * state.J;
        Vec6r ap = adV*xidot - adxi*state.a;
        VecXr cp = state.J.transpose() * (_Md*state.a - adV.transpose() * _Md * V);
        VecXr Qe_p = state.J.transpose() * wb;

        // generalized force from tendons
        VecXr Qa_p = VecXr::Zero(Qe_p.size());
        for (const auto& tendon : _tendons)
        {
            if (s > tendon.s_end)
                continue;
            
            Vec3r r = tendon.r(s);
            Vec3r rp = tendon.r_prime(s);
            Real tau = tendon.tau(t);

            Vec3r t = rp + xi.block<3,1>(0,0) - Math::so3_hat(r) * xi.block<3,1>(3,0);
            Real tn = t.norm();
            if (tn < 1e-10)
                continue;

            Vec3r t_dir = t / tn;
            Vec6r I_ri_t_dir;
            I_ri_t_dir.block<3,1>(0,0) = t_dir;
            I_ri_t_dir.block<3,1>(3,0) = Math::so3_hat(r) * t_dir;
            Qa_p += -tau * Phi.transpose() * I_ri_t_dir;
        }

        Vec3r p = state.T.block<3,1>(0,3);
        Vec6r xi_diff = xi - _xi_star;
        Real PEp = 0.5*xi_diff.transpose() * _Kd * xi_diff;
        PEp += _rho * _area * p.dot(_a_grav);
        Real KEp = 0.5*V.transpose()*_Md*V;

        ContinuumRobotState derivative {
            state.n,
            Tp,
            Jp,
            ap,
            Mp,
            cp,
            Qe_p + Qa_p,
            PEp,
            KEp
        };

        return derivative;
    }

    ContinuumRobotStateChristoffel dynamicsODEChristoffel(Real s, const ContinuumRobotStateChristoffel& state, const IntegrationParams& params)
    {
        VecXr q = params.q;
        VecXr qdot = params.qdot;
        Real t = params.t;

        StrainBasisMat Phi = _strain_basis(s);
        Vec6r xi = Phi*q + _xi_star;
        Vec6r xidot = Phi*qdot;
        Mat6r adxi = Math::se3_ad(xi);
        Mat6r adxidot = Math::se3_ad(xidot);
        Vec6r V = state.J*qdot;
        Mat6r adV = Math::se3_ad(V);
        Mat6r adbarMV = Math::se3_adbar(_Md*V);

        Mat3r R = state.T.block<3,3>(0,0);
        Vec6r wb = Vec6r::Zero();
        wb.head<3>() = R.transpose() * _a_grav * _rho * _area;

        Mat4r Tp = state.T * Math::se3_hat(xi);
        StrainBasisMat Jp = Phi - adxi*state.J;
        MatXr Mp = state.J.transpose() * _Md * state.J;
        StrainBasisMat Ap = adV*Phi - adxidot*state.J - adxi*state.A;
        MatXr Cp = 0.5*state.J.transpose() * (_Md*state.A - adV.transpose()*_Md*state.J + adbarMV*state.J);
        VecXr Qe_p = state.J.transpose() * wb;

        // generalized force from tendons
        VecXr Qa_p = VecXr::Zero(Qe_p.size());
        for (const auto& tendon : _tendons)
        {
            if (s > tendon.s_end)
                continue;

            Vec3r r = tendon.r(s);
            Vec3r rp = tendon.r_prime(s);
            Real tau = tendon.tau(t);

            Vec3r t = rp + xi.block<3,1>(0,0) - Math::so3_hat(r) * xi.block<3,1>(3,0);
            Real tn = t.norm();
            if (tn < 1e-10)
                continue;

            Vec3r t_dir = t / tn;
            Vec6r I_ri_t_dir;
            I_ri_t_dir.block<3,1>(0,0) = t_dir;
            I_ri_t_dir.block<3,1>(3,0) = Math::so3_hat(r) * t_dir;
            Qa_p += -tau * Phi.transpose() * I_ri_t_dir;
        }

        Vec3r p = state.T.block<3,1>(0,3);
        Vec6r xi_diff = xi - _xi_star;
        Real PEp = 0.5*xi_diff.transpose() * _Kd * xi_diff;
        PEp += _rho * _area * p.dot(_a_grav);
        Real KEp = 0.5*V.transpose()*_Md*V;

        ContinuumRobotStateChristoffel derivative {
            state.n,
            Tp,
            Jp,
            Ap,
            Mp,
            Cp,
            Qe_p + Qa_p,
            PEp,
            KEp
        };

        return derivative;
    }

    ContinuumRobotStateControlChristoffel dynamicsODEControl(Real s, const ContinuumRobotStateControlChristoffel& state, const IntegrationParams& params)
    {
        VecXr q = params.q;
        VecXr qdot = params.qdot;
        Real t = params.t;

        StrainBasisMat Phi = _strain_basis(s);
        Vec6r xi = Phi*q + _xi_star;
        Vec6r xidot = Phi*qdot;
        Mat6r adxi = Math::se3_ad(xi);
        Mat6r adxidot = Math::se3_ad(xidot);
        Vec6r V = state.J*qdot;
        Mat6r adV = Math::se3_ad(V);
        Mat6r adbarMV = Math::se3_adbar(_Md*V);

        Mat3r R = state.T.block<3,3>(0,0);
        Vec6r wb = Vec6r::Zero();
        wb.head<3>() = R.transpose() * _a_grav * _rho * _area;

        Mat4r Tp = state.T * Math::se3_hat(xi);
        StrainBasisMat Jp = Phi - adxi*state.J;
        MatXr Mp = state.J.transpose() * _Md * state.J;
        StrainBasisMat Ap = adV*Phi - adxidot*state.J - adxi*state.A;
        MatXr Cp = 0.5*state.J.transpose() * (_Md*state.A - adV.transpose()*_Md*state.J + adbarMV*state.J);
        VecXr Qe_p = state.J.transpose() * wb;

        MatXr Sp = MatXr::Zero(_n, _tendons.size());
        for (unsigned ti = 0; ti < _tendons.size(); ti++)
        {
            const Tendon& tendon = _tendons[ti];
            if (s > tendon.s_end)
                continue;
            
            Vec3r r = tendon.r(s);
            Vec3r rp = tendon.r_prime(s);

            Vec3r t = rp + xi.block<3,1>(0,0) - Math::so3_hat(r) * xi.block<3,1>(3,0);
            Real tn = t.norm();
            if (tn < 1e-10)
                continue;

            Vec3r t_dir = t / tn;
            Vec6r I_ri_t_dir;
            I_ri_t_dir.block<3,1>(0,0) = t_dir;
            I_ri_t_dir.block<3,1>(3,0) = Math::so3_hat(r) * t_dir;
            Sp.col(ti) = -Phi.transpose() * I_ri_t_dir;
        }

        Vec3r p = state.T.block<3,1>(0,3);
        Vec6r xi_diff = xi - _xi_star;
        Real PEp = 0.5*xi_diff.transpose() * _Kd * xi_diff;
        PEp += _rho * _area * p.dot(_a_grav);
        Real KEp = 0.5*V.transpose()*_Md*V;

        ContinuumRobotStateControlChristoffel derivative {
            state.n,
            state.n_tendons,
            Tp,
            Jp,
            Ap,
            Mp,
            Cp,
            Qe_p,
            Sp,
            PEp,
            KEp
        };

        return derivative;
    }

    VecXr timeDerivative(Real t, const VecXr& q_qdot)
    {
        VecXr q = q_qdot(Eigen::seqN(0,_n));
        VecXr qdot = q_qdot(Eigen::seqN(_n, _n));

        IntegrationParams params;
        params.q = q;
        params.qdot = qdot;
        params.t = t;

        std::vector<ContinuumRobotState> output = Math::RK4<ContinuumRobotState, IntegrationParams>(
            _state0, _s_ips, params,
            [this](Real s, const ContinuumRobotState& state, const IntegrationParams& params) { return this->dynamicsODE(s, state, params); },
            _s_ip_discontinuity_indices
        );
        const ContinuumRobotState& end = output.back();
        VecXr RHS = end.Q - _K*q - end.c;
        VecXr qdd = end.M.partialPivLu().solve(RHS);

        VecXr qd_qdd = VecXr::Zero(2*_n);
        qd_qdd(Eigen::seqN(0, _n)) = qdot;
        qd_qdd(Eigen::seqN(_n, _n)) = qdd;
        return qd_qdd;
    }

    VecXr controlTimeDerivative(Real t, const VecXr& q_qdot, const ControlTimeIntegrationParams& params)
    {
        VecXr q = q_qdot(Eigen::seqN(0,_n));
        VecXr qdot = q_qdot(Eigen::seqN(_n, _n));

        IntegrationParams int_params;
        int_params.q = q;
        int_params.qdot = qdot;
        int_params.t = t;

        std::vector<ContinuumRobotStateControlChristoffel> output = Math::RK4<ContinuumRobotStateControlChristoffel, IntegrationParams>(
            _state0_control, _s_ips, int_params,
            [this](Real s, const ContinuumRobotStateControlChristoffel& state, const IntegrationParams& int_params) { return this->dynamicsODEControl(s, state, int_params); },
            _s_ip_discontinuity_indices
        );
        const ContinuumRobotStateControlChristoffel& end = output.back();

        VecXr desired_traj = params.desired_trajectory(t);
        VecXr q_des = desired_traj(Eigen::seqN(0, _n));
        VecXr qd_des = desired_traj(Eigen::seqN(_n, _n));
        VecXr qdd_des = desired_traj(Eigen::seqN(2*_n, _n));

        VecXr v = qd_des - params.Lambda*(q - q_des);
        VecXr a = qdd_des - params.Lambda*(qdot - qd_des);
        VecXr rc = (qdot - qd_des) + params.Lambda*(q - q_des);

        VecXr RHS = end.M*a + end.C*v + _K*q - params.Kgain*rc - end.Q;
        VecXr tau = end.S.partialPivLu().solve(RHS);
        VecXr qdd = end.M.partialPivLu().solve(-end.C*qdot - _K*q + end.Q + end.S*tau);

        VecXr qd_qdd = VecXr::Zero(2*_n);
        qd_qdd(Eigen::seqN(0, _n)) = qdot;
        qd_qdd(Eigen::seqN(_n, _n)) = qdd;
        return qd_qdd;
    }


    ImplicitMidpointOutput implicitMidpointStep(const VecXr& qk, const VecXr& qdk, Real tk, Real h, Real tol=1e-4)
    {
        IntegrationParams params;
        params.q = qk + h/2*qdk;
        params.qdot = qdk;
        params.t = tk + h/2;

        ImplicitMidpointOutput midpoint_output;

        unsigned MAX_ITER = 1000;
        for (unsigned j = 0; j < MAX_ITER; j++)
        {
            // integrate ODE to get state along robot
            std::vector<ContinuumRobotState> output = Math::RK4<ContinuumRobotState, IntegrationParams>(
                _state0, _s_ips, params,
                [this](Real s, const ContinuumRobotState& state, const IntegrationParams& params) {return this->dynamicsODE(s, state, params);},
                _s_ip_discontinuity_indices
            );

            const ContinuumRobotState& end = output.back();

            MatXr H = 2.0/h * end.M + h/2.0*_K;
            VecXr b = 2.0/h * end.M * qdk - end.c - _K*qk + end.Q;

            VecXr qd_new = H.partialPivLu().solve(b);
            VecXr q_new = qk + h/2.0*qd_new;

            Real qnorm = (q_new - params.q).norm()/_n;
            Real qdnorm = (qd_new - params.qdot).norm()/_n;

            params.q = q_new;
            params.qdot = qd_new;

            midpoint_output.iter_to_convergence = j;
            midpoint_output.tip_state = end;
            if (qnorm < tol && qdnorm < tol)
                break;
        }

        midpoint_output.n = _n;
        midpoint_output.q = 2*params.q - qk;
        midpoint_output.qdot = 2*params.qdot - qdk;
        midpoint_output.t = tk + h;

        // std::cout << "Iter to convergence: " << midpoint_output.iter_to_convergence << std::endl;

        return midpoint_output;
    }

    ImplicitMidpointOutputChristoffel implicitMidpointStepChristoffel(const VecXr& qk, const VecXr& qdk, Real tk, Real h, Real tol=1e-4)
    {
        IntegrationParams params;
        params.q = qk + h/2*qdk;
        params.qdot = qdk;
        params.t = tk + h/2;

        ImplicitMidpointOutputChristoffel midpoint_output;

        unsigned MAX_ITER = 1000;
        for (unsigned j = 0; j < MAX_ITER; j++)
        {
            // integrate ODE to get state along robot
            std::vector<ContinuumRobotStateChristoffel> output = Math::RK4<ContinuumRobotStateChristoffel, IntegrationParams>(
                _state0_C, _s_ips, params,
                [this](Real s, const ContinuumRobotStateChristoffel& state, const IntegrationParams& params) {return this->dynamicsODEChristoffel(s, state, params);},
                _s_ip_discontinuity_indices
            );

            const ContinuumRobotStateChristoffel& end = output.back();

            MatXr H = 2.0/h * end.M + 2*end.C + h/2.0*_K;
            VecXr b = 2.0/h * end.M * qdk + end.C*params.qdot - _K*qk + end.Q;

            VecXr qd_new = H.partialPivLu().solve(b);
            VecXr q_new = qk + h/2.0*qd_new;

            Real qnorm = (q_new - params.q).norm()/_n;
            Real qdnorm = (qd_new - params.qdot).norm()/_n;

            params.q = q_new;
            params.qdot = qd_new;

            midpoint_output.iter_to_convergence = j;
            midpoint_output.tip_state = end;
            if (qnorm < tol && qdnorm < tol)
                break;
        }

        midpoint_output.n = _n;
        midpoint_output.q = 2*params.q - qk;
        midpoint_output.qdot = 2*params.qdot - qdk;
        midpoint_output.t = tk + h;

        // std::cout << "Iter to convergence: " << midpoint_output.iter_to_convergence << std::endl;

        return midpoint_output;
    }

    ImplicitMidpointOutputChristoffel implicitMidpointStepControlChristoffel(const VecXr& qk, const VecXr& qdk, Real tk, Real h, const ControlTimeIntegrationParams& time_params, Real tol=1e-4)
    {
        IntegrationParams params;
        params.q = qk + h/2*qdk;
        params.qdot = qdk;
        params.t = tk + h/2;

        ImplicitMidpointOutputChristoffel midpoint_output;

        unsigned MAX_ITER = 1000;
        for (unsigned j = 0; j < MAX_ITER; j++)
        {
            // integrate ODE to get state along robot
            std::vector<ContinuumRobotStateControlChristoffel> output = Math::RK4<ContinuumRobotStateControlChristoffel, IntegrationParams>(
                _state0_control, _s_ips, params,
                [this](Real s, const ContinuumRobotStateControlChristoffel& state, const IntegrationParams& int_params) { return this->dynamicsODEControl(s, state, int_params); },
                _s_ip_discontinuity_indices
            );
            const ContinuumRobotStateControlChristoffel& end = output.back();

            // approximation: compute motor torque explicitly
            VecXr desired_traj = time_params.desired_trajectory(params.t);
            VecXr q_des = desired_traj(Eigen::seqN(0, _n));
            VecXr qd_des = desired_traj(Eigen::seqN(_n, _n));
            VecXr qdd_des = desired_traj(Eigen::seqN(2*_n, _n));

            VecXr v = qd_des - time_params.Lambda*(params.q - q_des);
            VecXr a = qdd_des - time_params.Lambda*(params.qdot - qd_des);
            VecXr rc = (params.qdot - qd_des) + time_params.Lambda*(params.q - q_des);

            VecXr RHS = end.M*a + end.C*v + _K*params.q - time_params.Kgain*rc - end.Q;
            VecXr tau = end.S.partialPivLu().solve(RHS);
            VecXr Q_tau = end.S*tau;

            // solve implicit midpoint system
            // MatXr H = 2.0/h * end.M + 2*end.C + h/2.0*_K;
            // VecXr b = 2.0/h * end.M * qdk + end.C*params.qdot - _K*qk + end.Q + Q_tau;

            MatXr I = MatXr::Identity(_n, _n);
            const MatXr& Lambda = time_params.Lambda;
            const MatXr& G = time_params.Kgain;

            MatXr H = end.M*(2.0/h*I + Lambda) + 
                end.C*(2*I + h/2.0*Lambda) +
                G*(I + h/2.0*Lambda);
            VecXr b = end.M*(2.0/h*qdk + qdd_des + Lambda*qd_des) +
                end.C*params.qdot +
                (end.C + G)*(qd_des + Lambda*(q_des - qk));


            // MatXr H = 2.0/h*end.M + end.C + h/2.0*_K;
            // VecXr b = 2.0/h*end.M*qdk - end.C*qdk - h/2.0*_K*qdk - 2*_K*qk + 2*end.Q + 2*Q_tau;

            VecXr qd_new = H.partialPivLu().solve(b);
            VecXr q_new = qk + h/2.0*qd_new;

            Real qnorm = (q_new - params.q).norm()/_n;
            Real qdnorm = (qd_new - params.qdot).norm()/_n;

            params.q = q_new;
            params.qdot = qd_new;

            midpoint_output.iter_to_convergence = j;
            // midpoint_output.tip_state = end;
            if (qnorm < tol && qdnorm < tol)
                break;
        }

        midpoint_output.n = _n;
        midpoint_output.q = 2*params.q - qk;
        midpoint_output.qdot = 2*params.qdot - qdk;
        midpoint_output.t = tk + h;

        std::cout << "Iter to convergence: " << midpoint_output.iter_to_convergence << std::endl;

        return midpoint_output;
    }

    std::vector<VecXr> simulateRobot_RK4(unsigned num_steps, Real h)
    {
        std::vector<Real> ts(num_steps+1);
        for (unsigned i = 0; i < ts.size(); i++)
            ts[i] = i*h;

        VecXr q_qd0 = VecXr::Zero(2*_n);
        q_qd0(Eigen::seqN(0, _n)) = _q;
        q_qd0(Eigen::seqN(_n, _n)) = _qdot;

        auto t1 = std::chrono::high_resolution_clock::now();
        std::vector<VecXr> output = Math::RK4<VecXr>(q_qd0, ts,
            [this](Real t, const VecXr& state) { return this->timeDerivative(t, state); }
        );
        auto t2 = std::chrono::high_resolution_clock::now();
        double elapsed_ms = std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count()/1.0e6;
        std::cout << "Simulating " << num_steps << " steps with RK4 " << " took " << elapsed_ms << " ms." << std::endl;
        
        std::vector<VecXr> qs(output.size());
        for (unsigned i = 0; i < output.size(); i++)
        {
            qs[i] = output[i](Eigen::seqN(0, _n));
        }

        return qs;
    }

    std::vector<VecXr> simulateRobot_IMM(unsigned num_steps, Real h, bool use_christoffel=false, Real tol=1e-4)
    {
        std::vector<VecXr> qs(num_steps+1);
        std::vector<Real> KEs(num_steps+1);
        std::vector<Real> PEs(num_steps+1);

        Real t = 0;

        VecXr qk = _q;
        VecXr qdk = _qdot;

        KEs[0] = 0;
        PEs[0] = 0;
        qs[0] = _q;

        int total_iterations = 0;
        auto t1 = std::chrono::high_resolution_clock::now();
        for (unsigned i = 0; i < num_steps; i++)
        {
            if (use_christoffel)
            {
                ImplicitMidpointOutputChristoffel output = implicitMidpointStepChristoffel(qk, qdk, t, h, tol);
                qk = output.q;
                qdk = output.qdot;
                t = output.t;
                total_iterations += output.iter_to_convergence;

                KEs[i+1] = output.tip_state.KE;
                PEs[i+1] = output.tip_state.PE;
                qs[i+1] = qk;
            }
            else
            {
                ImplicitMidpointOutput output = implicitMidpointStep(qk, qdk, t, h, tol);
                qk = output.q;
                qdk = output.qdot;
                t = output.t;
                total_iterations += output.iter_to_convergence;

                KEs[i+1] = output.tip_state.KE;
                PEs[i+1] = output.tip_state.PE;
                qs[i+1] = qk;
            }
            
        }
        auto t2 = std::chrono::high_resolution_clock::now();
        double elapsed_ms = std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count()/1.0e6;
        std::cout << "Simulating " << num_steps << " steps with tolerance " << tol << " took " << elapsed_ms << " ms." << std::endl;

        // for (unsigned i = 0; i < num_steps; i++)
        // {
        //     std::cout << "KE " << i << ": " << KEs[i] << std::endl;
        // }

        std::cout << "Total IMM iterations: " << total_iterations << std::endl;

        return qs;
    }

    std::vector<VecXr> simulateRobotControl_RK4(unsigned num_steps, Real h, const ControlTimeIntegrationParams& params)
    {
        std::vector<Real> ts(num_steps+1);
        for (unsigned i = 0; i < ts.size(); i++)
            ts[i] = i*h;

        VecXr q_qd0 = VecXr::Zero(2*_n);
        q_qd0(Eigen::seqN(0, _n)) = _q;
        q_qd0(Eigen::seqN(_n, _n)) = _qdot;

        auto t1 = std::chrono::high_resolution_clock::now();
        std::vector<VecXr> output = Math::RK4<VecXr, ControlTimeIntegrationParams>(q_qd0, ts, params,
            [this](Real t, const VecXr& state, const ControlTimeIntegrationParams& params) { return this->controlTimeDerivative(t, state, params); }
        );
        auto t2 = std::chrono::high_resolution_clock::now();
        double elapsed_ms = std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count()/1.0e6;
        std::cout << "Simulating " << num_steps << " steps with RK4 " << " took " << elapsed_ms << " ms." << std::endl;
        
        std::vector<VecXr> qs(output.size());
        for (unsigned i = 0; i < output.size(); i++)
        {
            qs[i] = output[i](Eigen::seqN(0, _n));
        }

        return qs;
    }

    std::vector<VecXr> simulateRobotControl_IMM(unsigned num_steps, Real h, const ControlTimeIntegrationParams& params, Real tol=1e-4)
    {
        std::vector<VecXr> qs(num_steps+1);
        qs[0] = _q;

        Real t = 0;

        VecXr qk = _q;
        VecXr qdk = _qdot;

        auto t1 = std::chrono::high_resolution_clock::now();
        for (unsigned i = 0; i < num_steps; i++)
        {
            ImplicitMidpointOutputChristoffel output = implicitMidpointStepControlChristoffel(qk, qdk, t, h, params, tol);
            qk = output.q;
            qdk = output.qdot;
            t = output.t;

            qs[i+1] = qk;
        }
        auto t2 = std::chrono::high_resolution_clock::now();
        double elapsed_ms = std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count()/1.0e6;
        std::cout << "Simulating " << num_steps << " steps with IMM with tolerance " << tol << " took " << elapsed_ms << " ms." << std::endl;

        return qs;
    }

    

};