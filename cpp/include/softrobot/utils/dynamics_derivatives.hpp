#ifndef SOFTROBOT_UTILS_DYNAMICS_DERIVATIVES_HPP_
#define SOFTROBOT_UTILS_DYNAMICS_DERIVATIVES_HPP_

#include <Eigen/Dense>
#include "adjoint_utils.hpp" // defines adj_xi and hat()

namespace softrobot
{

    template <typename Scalar>
    void compute_forward_pass_terms(
        const Scalar &h,
        const Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &B_Z1,
        const Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &B_Z2,
        const Eigen::Matrix<Scalar, -1, 1> &q,
        const Eigen::Matrix<Scalar, -1, 1> &qd,
        const Eigen::Matrix<Scalar, -1, 1> &qdd,
        const Eigen::Matrix<Scalar, 6, 1> &xi_star,
        Eigen::Matrix<Scalar, 6, 1> &omega,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &Z,
        Eigen::Matrix<Scalar, 4, 4> &g_h,
        Eigen::Matrix<Scalar, 6, 6> &T,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &S,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &Sd,
        Eigen::Matrix<Scalar, 4, 1> &f,
        Eigen::Matrix<Scalar, 4, 1> &fd,
        Eigen::Matrix<Scalar, 24, 6> &adjOmegap,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &dSdq_qd,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &dSdq_qdd,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &dSddq_qd)
    {
        using namespace Eigen;

        const Scalar Zc = std::sqrt(Scalar(3)) / Scalar(12);
        const Scalar hp2 = h * h;
        const Scalar Zchp2 = Zc * hp2;

        Matrix<Scalar, 6, 1> xi_Z1 = B_Z1 * q + xi_star;
        Matrix<Scalar, 6, 1> xi_Z2 = B_Z2 * q + xi_star;
        Matrix<Scalar, 6, 1> xid_Z1 = B_Z1 * qd;
        Matrix<Scalar, 6, 1> xid_Z2 = B_Z2 * qd;
        Matrix<Scalar, 6, 1> xidd_Z1 = B_Z1 * qdd;
        Matrix<Scalar, 6, 1> xidd_Z2 = B_Z2 * qdd;

        omega = h / Scalar(2) * (xi_Z1 + xi_Z2) + Zchp2 * adj_xi(xi_Z1) * xi_Z2;
        Z = h / Scalar(2) * (B_Z1 + B_Z2) + Zchp2 * (adj_xi(xi_Z1) * B_Z2 - adj_xi(xi_Z2) * B_Z1);

        Matrix<Scalar, 6, 1> omegad = Z * qd;
        Matrix<Scalar, 6, Eigen::Dynamic> Zd = Zchp2 * (adj_xi(xid_Z1) * B_Z2 - adj_xi(xid_Z2) * B_Z1);
        Matrix<Scalar, 6, Eigen::Dynamic> Zdd = Zchp2 * (adj_xi(xidd_Z1) * B_Z2 - adj_xi(xidd_Z2) * B_Z1);

        auto omegahat = hat(omega);
        auto omegahat2 = omegahat * omegahat;
        auto omegahat3 = omegahat2 * omegahat;

        Matrix<Scalar, 6, 6> I_theta = Matrix<Scalar, 6, 6>::Identity();
        I_theta.template block<3, 3>(3, 3).setZero();

        f.setZero();
        fd.setZero();
        Matrix<Scalar, 4, 1> fdd = Matrix<Scalar, 4, 1>::Zero();

        adjOmegap.template block<6, 6>(0, 0) = adj_xi(omega);
        for (int i = 1; i < 4; ++i)
            adjOmegap.template block<6, 6>(i * 6, 0) = adjOmegap.template block<6, 6>((i - 1) * 6, 0) * adjOmegap.template block<6, 6>(0, 0);

        Matrix<Scalar, 24, 6> adjOmegapd;
        adjOmegapd.template block<6, 6>(0, 0) = adj_xi(omegad);
        for (int i = 1; i < 4; ++i)
            adjOmegapd.template block<6, 6>(i * 6, 0) = adjOmegapd.template block<6, 6>((i - 1) * 6, 0) * adjOmegap.template block<6, 6>(0, 0) +
                                                        adjOmegap.template block<6, 6>((i - 1) * 6, 0) * adjOmegapd.template block<6, 6>(0, 0);

        auto k = omega.template head<3>();
        Scalar theta = k.norm();
        auto kd = omegad.template head<3>();
        // Scalar thetad = (kd.transpose() * k)(0) / theta;
        Scalar thetad = (theta > Scalar(1e-10)) ? kd.dot(k) / theta : Scalar(0);


        T.setIdentity();
        Eigen::Matrix<Scalar, 6, 6> Td = Eigen::Matrix<Scalar, 6, 6>::Zero();


        

        if (theta <= Scalar(1e-2))
        {
            g_h.setIdentity();
            g_h += omegahat + Scalar(0.5) * omegahat2 + Scalar(1.0 / 6.0) * omegahat3;
            f << Scalar(0.5), Scalar(1.0 / 6.0), Scalar(1.0 / 24.0), Scalar(1.0 / 120.0);
            for (int i = 0; i < 4; ++i) {
                T += f(i) * adjOmegap.template block<6, 6>(i * 6, 0);
                Td += f(i) * adjOmegapd.template block<6, 6>(i * 6, 0);
            }
        }
        else
        {
            Scalar tp2 = theta * theta;
            Scalar tp3 = tp2 * theta;
            Scalar tp4 = tp3 * theta;
            Scalar tp5 = tp4 * theta;
            Scalar tp6 = tp5 * theta;
            Scalar tp7 = tp6 * theta;

            Scalar sintheta = std::sin(theta);
            Scalar costheta = std::cos(theta);

            Scalar t1 = theta * sintheta;
            Scalar t2 = theta * costheta;
            Scalar t3 = -8 + (8 - tp2) * costheta + 5 * t1;
            Scalar t4 = -8 * theta + (15 - tp2) * sintheta - 7 * t2;
            Scalar t3d = 5 * sintheta + sintheta * (tp2 - 8) + 3 * theta * costheta;
            Scalar t4d = -8 + 5 * theta * sintheta + (15 - tp2) * costheta - 7 * costheta;

            f(0) = (4 - 4 * costheta - t1) / (2 * tp2);
            f(1) = (4 * theta - 5 * sintheta + t2) / (2 * tp3);
            f(2) = (2 - 2 * costheta - t1) / (2 * tp4);
            f(3) = (2 * theta - 3 * sintheta + t2) / (2 * tp5);

            fd(0) = t3 / (2 * tp3);
            fd(1) = t4 / (2 * tp4);
            fd(2) = t3 / (2 * tp5);
            fd(3) = t4 / (2 * tp6);

            fdd(0) = (theta * t3d - 3 * t3) / (2 * tp4);
            fdd(1) = (theta * t4d - 4 * t4) / (2 * tp5);
            fdd(2) = (theta * t3d - 5 * t3) / (2 * tp6);
            fdd(3) = (theta * t4d - 6 * t4) / (2 * tp7);

            g_h.setIdentity();
            g_h += omegahat + (1 - costheta) / tp2 * omegahat2 + (theta - sintheta) / tp3 * omegahat3;
            T.setIdentity();
            for (int i = 0; i < 4; ++i)
                T += f(i) * adjOmegap.template block<6, 6>(i * 6, 0);

            Matrix<Scalar, 6, 6> Td = Matrix<Scalar, 6, 6>::Zero();
            for (int i = 0; i < 4; ++i)
                Td += fd(i) * thetad * adjOmegap.template block<6, 6>(i * 6, 0) + f(i) * adjOmegapd.template block<6, 6>(i * 6, 0);

        }

        
        Matrix<Scalar, 6, 1> Zqdd = Z * qdd;
        Matrix<Scalar, 6, 1> Zdqd = Zd * qd;

        S = T * Z;
        Matrix<Scalar, 6, Eigen::Dynamic> TZd = T * Zd;
        Sd = Td * Z + TZd;
        

        dSdq_qd = TZd;
        dSdq_qdd = T * Zdd;
        dSddq_qd = Td * Zd;
        using Matrix6 = Eigen::Matrix<Scalar, 6, 6>;
        using Vector6 = Eigen::Matrix<Scalar, 6, 1>;

        // Assume: f, fd, fdd: Eigen::Matrix<Scalar, 4, 1>
        // omegad, omega, Z, Zqdd, Zd, Zdqd, I_theta: defined matrices/vectors
        // adjOmegap, adjOmegapd: Eigen::Matrix<Scalar, >=24, 6>
        // adj_xi(Vector6) → Matrix6
        // dSdq_qd, dSdq_qdd, dSddq_qd: mutable outputs

        if (theta <= Scalar(1e-2))
        {
            for (int r = 0; r < 4; ++r)
            {
                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6 adj1;
                    if (u == 1)
                        adj1 = Matrix6::Identity();
                    else
                        adj1 = adjOmegap.template block<6, 6>((u - 2) * 6, 0);

                    Matrix6 adj2;
                    if (u == r + 1)
                        adj2 = Matrix6::Identity();
                    else
                        adj2 = adjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Vector6 temp1 = adj2 * omegad;
                    dSdq_qd -= f(r) * adj1 * adj_xi(temp1) * Z;

                    Vector6 temp2 = adj2 * Zqdd;
                    dSdq_qdd -= f(r) * adj1 * adj_xi(temp2) * Z;

                    Vector6 temp3 = adj2 * Zdqd;
                    dSddq_qd -= f(r) * adj1 * adj_xi(temp3) * Z;

                    Vector6 temp4 = adj2 * omegad;
                    dSddq_qd -= f(r) * adj1 * adj_xi(temp4) * Zd;

                    for (int p = 1; p < u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == u - 1)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((u - p - 2) * 6, 0);

                        Vector6 temp5 = adj4 * adjOmegapd.template block<6, 6>(0, 0) * adj2 * omegad;
                        dSddq_qd -= f(r) * adj3 * adj_xi(temp5) * Z;
                    }

                    for (int p = 1; p <= r - u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == r - u)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((r - u - p) * 6, 0);

                        Vector6 temp6 = adj4 * omegad;
                        dSddq_qd -= f(r) * adj1 * adjOmegapd.template block<6, 6>(0, 0) * adj3 * adj_xi(temp6) * Z;
                    }
                }
            }
        }
        else
        {
            for (int r = 0; r < 4; ++r)
            {
                Matrix6 adj_r = adjOmegap.template block<6, 6>(r * 6, 0);

                dSdq_qd += (fd(r) / theta) * adj_r * omegad * omega.transpose() * I_theta * Z;
                dSdq_qdd += (fd(r) / theta) * adj_r * Zqdd * omega.transpose() * I_theta * Z;
                dSddq_qd += (fd(r) / theta) * adj_r * Zdqd * omega.transpose() * I_theta * Z;

                Matrix6 term = fdd(r) * thetad * adj_r + fd(r) * adjOmegapd.template block<6, 6>(r * 6, 0);
                dSddq_qd += (1.0 / theta) * term * omegad * omega.transpose() * I_theta * Z;

                Matrix6 I = I_theta * Z;
                dSddq_qd += (fd(r) / theta) * adj_r * omegad * ( (omegad.transpose() * I - (thetad / theta) * (omega.transpose() * I)) + omega.transpose() * I_theta * Zd);

                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6 adj1;
                    if (u == 1)
                        adj1 = Matrix6::Identity();
                    else
                        adj1 = adjOmegap.template block<6, 6>((u - 2) * 6, 0);

                    Matrix6 adj2;

                    if (u == r + 1)
                        adj2 = Matrix6::Identity();
                    else
                        adj2 = adjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Vector6 temp8 = adj2 * omegad;
                    dSdq_qd -= f(r) * adj1 * adj_xi(temp8) * Z;

                    Vector6 temp9 = adj2 * Zqdd;
                    dSdq_qdd -= f(r) * adj1 * adj_xi(temp9) * Z;

                    Vector6 temp10 = adj2 * Zdqd;
                    dSddq_qd -= f(r) * adj1 * adj_xi(temp10) * Z;

                    Vector6 temp11 = adj2 * omegad;
                    dSddq_qd -= fd(r) * thetad * adj1 * adj_xi(temp11) * Z;

                    Vector6 temp12 = adj2 * omegad;
                    dSddq_qd -= f(r) * adj1 * adj_xi(temp12) * Zd;

                    for (int p = 1; p < u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == u - 1)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((u - p - 2) * 6, 0);

                        Vector6 temp13 = adj4 * adjOmegapd.template block<6, 6>(0, 0) * adj2 * omegad;
                        dSddq_qd -= f(r) * adj3 * adj_xi(temp13) * Z;
                    }

                    for (int p = 1; p <= r - u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == r - u)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((r - u - p) * 6, 0);

                        Vector6 temp14 = adj4 * omegad;
                        dSddq_qd -= f(r) * adj1 * adjOmegapd.template block<6, 6>(0, 0) * adj3 * adj_xi(temp14) * Z;
                    }
                }
            }
        }
    }

    template <typename Scalar>
    void compute_forward_pass_terms_rigid(
        const Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &B,
        const Eigen::Matrix<Scalar, -1, 1> &q,
        const Eigen::Matrix<Scalar, -1, 1> &qd,
        const Eigen::Matrix<Scalar, -1, 1> &qdd,
        const Eigen::Matrix<Scalar, 6, 1> &xi_star,
        Eigen::Matrix<Scalar, 6, 1> &omega,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &Z,
        Eigen::Matrix<Scalar, 4, 4> &g_h,
        Eigen::Matrix<Scalar, 6, 6> &T,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &S,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &Sd,
        Eigen::Matrix<Scalar, 4, 1> &f,
        Eigen::Matrix<Scalar, 4, 1> &fd,
        Eigen::Matrix<Scalar, 24, 6> &adjOmegap,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &dSdq_qd,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &dSdq_qdd,
        Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &dSddq_qd)
    {
        using namespace Eigen;

        omega = B * q + xi_star;
        Z = B;
        Matrix<Scalar, 6, 1> omegad = Z * qd;

        auto omegahat = hat(omega);
        auto omegahat2 = omegahat * omegahat;
        auto omegahat3 = omegahat2 * omegahat;

        Matrix<Scalar, 6, 6> I_theta = Matrix<Scalar, 6, 6>::Identity();
        I_theta.template block<3, 3>(3, 3).setZero();

        f.setZero();
        fd.setZero();
        Matrix<Scalar, 4, 1> fdd = Matrix<Scalar, 4, 1>::Zero();

        adjOmegap.template block<6, 6>(0, 0) = adj_xi(omega);
        for (int i = 1; i < 4; ++i)
            adjOmegap.template block<6, 6>(i * 6, 0) = adjOmegap.template block<6, 6>((i - 1) * 6, 0) * adjOmegap.template block<6, 6>(0, 0);

        Matrix<Scalar, 24, 6> adjOmegapd;
        adjOmegapd.template block<6, 6>(0, 0) = adj_xi(omegad);
        for (int i = 1; i < 4; ++i)
            adjOmegapd.template block<6, 6>(i * 6, 0) = adjOmegapd.template block<6, 6>((i - 1) * 6, 0) * adjOmegap.template block<6, 6>(0, 0) +
                                                        adjOmegap.template block<6, 6>((i - 1) * 6, 0) * adjOmegapd.template block<6, 6>(0, 0);

        auto k = omega.template head<3>();
        Scalar theta = k.norm();
        auto kd = omegad.template head<3>();
        // Scalar thetad = (kd.transpose() * k)(0) / theta;
        Scalar thetad = (theta > Scalar(1e-10)) ? (kd.transpose() * k)(0) / theta : Scalar(0);


        T.setIdentity();
        Eigen::Matrix<Scalar, 6, 6> Td = Eigen::Matrix<Scalar, 6, 6>::Zero();


         if (theta <= Scalar(1e-2))
        {
            g_h.setIdentity();
            g_h += omegahat + Scalar(0.5) * omegahat2 + Scalar(1.0 / 6.0) * omegahat3;
            f << Scalar(0.5), Scalar(1.0 / 6.0), Scalar(1.0 / 24.0), Scalar(1.0 / 120.0);
            for (int i = 0; i < 4; ++i) {
                T += f(i) * adjOmegap.template block<6, 6>(i * 6, 0);
                Td += f(i) * adjOmegapd.template block<6, 6>(i * 6, 0);
            }
        }
        else
        {
            Scalar tp2 = theta * theta;
            Scalar tp3 = tp2 * theta;
            Scalar tp4 = tp3 * theta;
            Scalar tp5 = tp4 * theta;
            Scalar tp6 = tp5 * theta;
            Scalar tp7 = tp6 * theta;

            Scalar sintheta = std::sin(theta);
            Scalar costheta = std::cos(theta);

            Scalar t1 = theta * sintheta;
            Scalar t2 = theta * costheta;
            Scalar t3 = -8 + (8 - tp2) * costheta + 5 * t1;
            Scalar t4 = -8 * theta + (15 - tp2) * sintheta - 7 * t2;
            Scalar t3d = 5 * sintheta + sintheta * (tp2 - 8) + 3 * theta * costheta;
            Scalar t4d = -8 + 5 * theta * sintheta + (15 - tp2) * costheta - 7 * costheta;

            f(0) = (4 - 4 * costheta - t1) / (2 * tp2);
            f(1) = (4 * theta - 5 * sintheta + t2) / (2 * tp3);
            f(2) = (2 - 2 * costheta - t1) / (2 * tp4);
            f(3) = (2 * theta - 3 * sintheta + t2) / (2 * tp5);

            fd(0) = t3 / (2 * tp3);
            fd(1) = t4 / (2 * tp4);
            fd(2) = t3 / (2 * tp5);
            fd(3) = t4 / (2 * tp6);

            fdd(0) = (theta * t3d - 3 * t3) / (2 * tp4);
            fdd(1) = (theta * t4d - 4 * t4) / (2 * tp5);
            fdd(2) = (theta * t3d - 5 * t3) / (2 * tp6);
            fdd(3) = (theta * t4d - 6 * t4) / (2 * tp7);

            g_h.setIdentity();
            g_h += omegahat + (1 - costheta) / tp2 * omegahat2 + (theta - sintheta) / tp3 * omegahat3;

            T.setIdentity();
            for (int i = 0; i < 4; ++i)
                T += f(i) * adjOmegap.template block<6, 6>(i * 6, 0);

            Matrix<Scalar, 6, 6> Td = Matrix<Scalar, 6, 6>::Zero();
            for (int i = 0; i < 4; ++i)
                Td += fd(i) * thetad * adjOmegap.template block<6, 6>(i * 6, 0) + f(i) * adjOmegapd.template block<6, 6>(i * 6, 0);

        }

        
        Matrix<Scalar, 6, 1> Zqdd = Z * qdd;

        S = T * Z;
        Sd = Td * Z;

        // dSdq_qd = TZd;
        // dSdq_qdd = T * Zdd;
        // dSddq_qd = Td * Zd;
        dSdq_qd.setZero();
        dSdq_qdd.setZero();
        dSddq_qd.setZero();

        using Matrix6 = Eigen::Matrix<Scalar, 6, 6>;
        using Vector6 = Eigen::Matrix<Scalar, 6, 1>;

        if (theta <= Scalar(1e-2))
        {
            for (int r = 0; r < 4; ++r)
            {
                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6 adj1;
                    if (u == 1)
                        adj1 = Matrix6::Identity();
                    else
                        adj1 = adjOmegap.template block<6, 6>((u - 2) * 6, 0);

                    Matrix6 adj2;
                    if (u == r + 1)
                        adj2 = Matrix6::Identity();
                    else
                        adj2 = adjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Vector6 temp1 = adj2 * omegad;
                    dSdq_qd -= f(r) * adj1 * adj_xi(temp1) * Z;

                    Vector6 temp2 = adj2 * Zqdd;
                    dSdq_qdd -= f(r) * adj1 * adj_xi(temp2) * Z;

                    for (int p = 1; p < u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == u - 1)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((u - p - 2) * 6, 0);

                        Vector6 temp3 = adj4 * adjOmegapd.template block<6, 6>(0, 0) * adj2 * omegad;
                        dSddq_qd -= f(r) * adj3 * adj_xi(temp3) * Z;
                    }

                    for (int p = 1; p <= r - u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == r - u)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((r - u - p) * 6, 0);

                        Vector6 temp4 = adj4 * omegad;
                        dSddq_qd -= f(r) * adj1 * adjOmegapd.template block<6, 6>(0, 0) * adj3 * adj_xi(temp4) * Z;
                    }
                }
            }
        }
        else
        {
            for (int r = 0; r < 4; ++r)
            {
                Matrix6 adj_r = adjOmegap.template block<6, 6>(r * 6, 0);

                Vector6 temp5 = omegad;
                dSdq_qd += (fd(r) / theta) * adj_r * temp5 * omega.transpose() * I_theta * Z;

                Vector6 temp6 = Zqdd;
                dSdq_qdd += (fd(r) / theta) * adj_r * temp6 * omega.transpose() * I_theta * Z;

                Matrix6 term = fdd(r) * thetad * adj_r + fd(r) * adjOmegapd.template block<6, 6>(r * 6, 0);
                dSddq_qd += (1.0 / theta) * term * omegad * omega.transpose() * I_theta * Z;

                Matrix6 I = I_theta * Z;
                dSddq_qd += (fd(r) / theta) * adj_r * omegad * (omegad.transpose() * I - (thetad / theta) * (omega.transpose() * I));

                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6 adj1;
                    if (u == 1)
                        adj1 = Matrix6::Identity();
                    else
                        adj1 = adjOmegap.template block<6, 6>((u - 2) * 6, 0);

                    Matrix6 adj2;
                    if (u == r + 1)
                        adj2 = Matrix6::Identity();
                    else
                        adj2 = adjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Vector6 temp8 = adj2 * omegad;
                    dSdq_qd -= f(r) * adj1 * adj_xi(temp8) * Z;

                    Vector6 temp9 = adj2 * Zqdd;
                    dSdq_qdd -= f(r) * adj1 * adj_xi(temp9) * Z;

                    Vector6 temp10 = adj2 * omegad;
                    dSddq_qd -= fd(r) * thetad * adj1 * adj_xi(temp10) * Z;

                    for (int p = 1; p < u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == u - 1)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((u - p - 2) * 6, 0);

                        Vector6 temp11 = adj4 * adjOmegapd.template block<6, 6>(0, 0) * adj2 * omegad;
                        dSddq_qd -= f(r) * adj3 * adj_xi(temp11) * Z;
                    }

                    for (int p = 1; p <= r - u; ++p)
                    {
                        Matrix6 adj3;
                        if (p == 1)
                            adj3 = Matrix6::Identity();
                        else
                            adj3 = adjOmegap.template block<6, 6>((p - 2) * 6, 0);

                        Matrix6 adj4;
                        if (p == r - u)
                            adj4 = Matrix6::Identity();
                        else
                            adj4 = adjOmegap.template block<6, 6>((r - u - p) * 6, 0);

                        Vector6 temp12 = adj4 * omegad;
                        dSddq_qd -= f(r) * adj1 * adjOmegapd.template block<6, 6>(0, 0) * adj3 * adj_xi(temp12) * Z;
                    }
                }
            }
        }
    }

    template <typename Scalar>
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> compute_dSTdqFC(
        const Scalar &h,
        const Eigen::Matrix<Scalar, 6, 1> &omega,
        const Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &Phi_Z1,
        const Eigen::Matrix<Scalar, 6, Eigen::Dynamic> &Phi_Z2,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &Z,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &T,
        const Eigen::Matrix<Scalar, 4, 1> &f,
        const Eigen::Matrix<Scalar, 4, 1> &fd,
        const Eigen::Matrix<Scalar, 24, 6> &adjOmegap,
        const Eigen::Matrix<Scalar, 6, 1> &F_C)
    {

        using namespace Eigen;
        using Matrix6s = Matrix<Scalar, 6, 6>;

        Scalar sqrt3 = std::sqrt(Scalar(3));
        Scalar Zchp2 = sqrt3 / Scalar(12) * h * h;

        Matrix<Scalar, 6, 1> TtFC = T.transpose() * F_C;
        Matrix<Scalar, Dynamic, Dynamic> dSTdq_FC = Zchp2 * (Phi_Z1.transpose() * coadjbar(TtFC) * Phi_Z2 -
                                                             Phi_Z2.transpose() * coadjbar(TtFC) * Phi_Z1);
        Scalar theta = omega.template head<3>().norm();
        Matrix<Scalar, 24, 6> coadjOmegap = Matrix<Scalar, 24, 6>::Zero();

        if (theta <= Scalar(1e-2))
        {
            for (int r = 0; r < 4; ++r)
            {
                coadjOmegap.template block<6, 6>(r * 6, 0) = std::pow(-1, r + 1) * adjOmegap.template block<6, 6>(r * 6, 0).transpose();
                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6s coadjOmegap1 = Matrix6s::Identity();
                    Matrix6s coadjOmegap2 = Matrix6s::Identity();

                    if (u > 1)
                        coadjOmegap1 = coadjOmegap.template block<6, 6>((u - 2) * 6, 0);
                    if (u <= r)
                        coadjOmegap2 = coadjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Matrix<Scalar, 6, 1> temp = coadjOmegap2 * F_C;
                    dSTdq_FC += std::pow(-1, r + 1) * f(r) * Z.transpose() *
                                coadjOmegap1 * coadjbar(temp) * Z;
                }
            }
        }
        else
        {
            Matrix<Scalar, 6, 6> I_theta = Matrix<Scalar, 6, 6>::Zero();
            I_theta.template block<3, 3>(0, 0).setIdentity();

            for (int r = 0; r < 4; ++r)
            {
                dSTdq_FC += (Scalar(1) / theta) * fd(r) * Z.transpose() *
                            adjOmegap.template block<6, 6>(r * 6, 0).transpose() *
                            F_C * omega.transpose() * I_theta * Z;

                coadjOmegap.template block<6, 6>(r * 6, 0) = std::pow(-1, r + 1) * adjOmegap.template block<6, 6>(r * 6, 0).transpose();

                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6s coadjOmegap1 = Matrix6s::Identity();
                    Matrix6s coadjOmegap2 = Matrix6s::Identity();

                    if (u > 1)
                        coadjOmegap1 = coadjOmegap.template block<6, 6>((u - 2) * 6, 0);
                    if (u <= r)
                        coadjOmegap2 = coadjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Matrix<Scalar, 6, 1> temp = coadjOmegap2 * F_C;
                    dSTdq_FC += std::pow(-1, r + 1) * f(r) * Z.transpose() *
                                coadjOmegap1 * coadjbar(temp) * Z;
                }
            }
        }

        return dSTdq_FC;
    }


template <typename Scalar>
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> compute_dSTdqFCRigid(
        const Eigen::Matrix<Scalar, 6, 1> &omega,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &Z,
        const Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> &T,
        const Eigen::Matrix<Scalar, 4, 1> &f,
        const Eigen::Matrix<Scalar, 4, 1> &fd,
        const Eigen::Matrix<Scalar, 24, 6> &adjOmegap,
        const Eigen::Matrix<Scalar, 6, 1> &F_C)
    {

        using namespace Eigen;
        using Matrix6s = Matrix<Scalar, 6, 6>;

        int ndof = 1;
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> dSTdq_FC = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(ndof, ndof);

        // Compute norm of first 3 elements of Omega
        Scalar theta = omega.template head<3>().norm();

        // Initialize coadjOmegap as a 24×6 zero matrix
        Eigen::Matrix<Scalar, 24, 6> coadjOmegap = Eigen::Matrix<Scalar, 24, 6>::Zero();


        if (theta <= Scalar(1e-2))
        {
            for (int r = 0; r < 4; ++r)
            {
                coadjOmegap.template block<6, 6>(r * 6, 0) = std::pow(-1, r + 1) * adjOmegap.template block<6, 6>(r * 6, 0).transpose();
                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6s coadjOmegap1 = Matrix6s::Identity();
                    Matrix6s coadjOmegap2 = Matrix6s::Identity();

                    if (u > 1)
                        coadjOmegap1 = coadjOmegap.template block<6, 6>((u - 2) * 6, 0);
                    if (u <= r)
                        coadjOmegap2 = coadjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Matrix<Scalar, 6, 1> temp = coadjOmegap2 * F_C;
                    dSTdq_FC += std::pow(-1, r + 1) * f(r) * Z.transpose() *
                                coadjOmegap1 * coadjbar(temp) * Z;
                }
            }
        }
        else
        {
            Matrix<Scalar, 6, 6> I_theta = Matrix<Scalar, 6, 6>::Zero();
            I_theta.template block<3, 3>(0, 0).setIdentity();

            for (int r = 0; r < 4; ++r)
            {
                dSTdq_FC += (Scalar(1) / theta) * fd(r) * Z.transpose() *
                            adjOmegap.template block<6, 6>(r * 6, 0).transpose() *
                            F_C * omega.transpose() * I_theta * Z;

                coadjOmegap.template block<6, 6>(r * 6, 0) = std::pow(-1, r + 1) * adjOmegap.template block<6, 6>(r * 6, 0).transpose();

                for (int u = 1; u <= r + 1; ++u)
                {
                    Matrix6s coadjOmegap1 = Matrix6s::Identity();
                    Matrix6s coadjOmegap2 = Matrix6s::Identity();

                    if (u > 1)
                        coadjOmegap1 = coadjOmegap.template block<6, 6>((u - 2) * 6, 0);
                    if (u <= r)
                        coadjOmegap2 = coadjOmegap.template block<6, 6>((r - u) * 6, 0);

                    Matrix<Scalar, 6, 1> temp = coadjOmegap2 * F_C;
                    dSTdq_FC += std::pow(-1, r + 1) * f(r) * Z.transpose() *
                                coadjOmegap1 * coadjbar(temp) * Z;
                }
            }
        }

        return dSTdq_FC;
    }

} // namespace softrobot

#endif // SOFTROBOT_UTILS_DYNAMICS_DERIVATIVES_HPP_
