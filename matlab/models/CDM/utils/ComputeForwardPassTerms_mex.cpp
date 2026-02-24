#include "mex.h"
#include <Eigen/Dense>
#include <cmath>

using namespace Eigen;

Matrix3d skew(const Vector3d& v) {
    Matrix3d m;
    m <<     0, -v(2),  v(1),
          v(2),     0, -v(0),
         -v(1),  v(0),     0;
    return m;
}

// se(3) adjoint matrix
MatrixXd adj_xi(const VectorXd& xi) {
    MatrixXd A(6, 6);
    A.setZero();
    Vector3d w = xi.head(3);
    Vector3d v = xi.tail(3);
    A.block<3,3>(0,0) = skew(w);
    A.block<3,3>(3,3) = skew(w);
    A.block<3,3>(3,0) = skew(v);
    return A;
}

// hat map for SE(3)
Matrix4d hat(const VectorXd& xi) {
    Matrix4d h = Matrix4d::Zero();
    h.block<3,3>(0,0) = skew(xi.head(3));
    h.block<3,1>(0,3) = xi.tail(3);
    return h;
}


void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {

    double h = mxGetScalar(prhs[0]);
    Map<const MatrixXd> B_Z1(mxGetPr(prhs[1]), mxGetM(prhs[1]), mxGetN(prhs[1]));
    Map<const MatrixXd> B_Z2(mxGetPr(prhs[2]), mxGetM(prhs[2]), mxGetN(prhs[2]));
    Map<const VectorXd> q(mxGetPr(prhs[3]), mxGetM(prhs[3]));
    Map<const VectorXd> qd(mxGetPr(prhs[4]), mxGetM(prhs[4]));
    Map<const VectorXd> qdd(mxGetPr(prhs[5]), mxGetM(prhs[5]));
    Map<const VectorXd> xi_star(mxGetPr(prhs[6]), mxGetM(prhs[6]));

    const int ndof = q.rows();
    const double Zc = std::sqrt(3.0) / 12.0;
    const double hp2 = h * h;
    const double Zchp2 = Zc * hp2;

    // === Intermediate Kinematics ===
    VectorXd xi_Z1 = B_Z1 * q + xi_star;
    VectorXd xi_Z2 = B_Z2 * q + xi_star;
    VectorXd xid_Z1 = B_Z1 * qd;
    VectorXd xid_Z2 = B_Z2 * qd;
    VectorXd xidd_Z1 = B_Z1 * qdd;
    VectorXd xidd_Z2 = B_Z2 * qdd;

    VectorXd omega = (h / 2.0) * (xi_Z1 + xi_Z2) + Zchp2 * adj_xi(xi_Z1) * xi_Z2;
    MatrixXd Z = (h / 2.0) * (B_Z1 + B_Z2) + Zchp2 * (adj_xi(xi_Z1) * B_Z2 - adj_xi(xi_Z2) * B_Z1);
    VectorXd omegad = Z * qd;
    MatrixXd Zd = Zchp2 * (adj_xi(xid_Z1) * B_Z2 - adj_xi(xid_Z2) * B_Z1);
    MatrixXd Zdd = Zchp2 * (adj_xi(xidd_Z1) * B_Z2 - adj_xi(xidd_Z2) * B_Z1);
        // === Initialize Output Components ===
    VectorXd f(4), fd(4), fdd(4);
    MatrixXd adjomegap(24, 6), adjomegapd(24, 6);
    MatrixXd T = MatrixXd::Identity(6, 6);
    MatrixXd Td = MatrixXd::Zero(6, 6);
    Matrix4d g_h;

    Vector3d k = omega.head(3);
    Vector3d kd = omegad.head(3);
    double theta = k.norm();
    double thetad;
    if (theta > 1e-8)
        thetad = (kd.transpose() * k)(0) / theta;
    else
        thetad = 0.0;


    Matrix4d omegahat = hat(omega);
    Matrix4d omegahatp2 = omegahat * omegahat;
    Matrix4d omegahatp3 = omegahatp2 * omegahat;

    // Compute adjomegap powers and derivatives
    MatrixXd adj1 = adj_xi(omega);
    MatrixXd adj1d = adj_xi(omegad);
    adjomegap.block(0,0,6,6) = adj1;
    adjomegap.block(6,0,6,6) = adj1 * adj1;
    adjomegap.block(12,0,6,6) = adjomegap.block(6,0,6,6) * adj1;
    adjomegap.block(18,0,6,6) = adjomegap.block(12,0,6,6) * adj1;

    adjomegapd.block(0,0,6,6) = adj1d;
    for (int i = 1; i < 4; ++i) {
        adjomegapd.block(i * 6, 0, 6, 6) =
            adjomegapd.block((i - 1) * 6, 0, 6, 6) * adj1 +
            adjomegap.block((i - 1) * 6, 0, 6, 6) * adj1d;
    }

    if (theta <= 1e-2) {
        f << 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120;
        fd.setZero(); fdd.setZero();

        g_h = Matrix4d::Identity() + omegahat + 0.5 * omegahatp2 + (1.0 / 6.0) * omegahatp3;

        for (int i = 0; i < 4; ++i) {
            T += f(i) * adjomegap.block(i * 6, 0, 6, 6);
            Td += f(i) * adjomegapd.block(i * 6, 0, 6, 6);
        }
    } else {
        double tp2 = theta * theta, tp3 = tp2 * theta;
        double tp4 = tp3 * theta, tp5 = tp4 * theta;
        double tp6 = tp5 * theta, tp7 = tp6 * theta;

        double sintheta = sin(theta);
        double costheta = cos(theta);
        double t1 = theta * sintheta, t2 = theta * costheta;
        double t3 = -8 + (8 - tp2) * costheta + 5 * t1;
        double t4 = -8 * theta + (15 - tp2) * sintheta - 7 * t2;
        double t3d = 5 * sintheta + sintheta * (tp2 - 8) + 3 * theta * costheta;
        double t4d = -8 + 5 * theta * sintheta + (15 - tp2) * costheta - 7 * costheta;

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

        g_h = Matrix4d::Identity() + omegahat +
              ((1 - costheta) / tp2) * omegahatp2 +
              ((theta - sintheta) / tp3) * omegahatp3;

        for (int i = 0; i < 4; ++i) {
            T += f(i) * adjomegap.block(i * 6, 0, 6, 6);
            Td += fd(i) * thetad * adjomegap.block(i * 6, 0, 6, 6) + f(i) * adjomegapd.block(i * 6, 0, 6, 6);
        }
    }

        // === Final Twist Jacobians ===
    MatrixXd S = T * Z;
    MatrixXd TZd = T * Zd;
    MatrixXd Sd = Td * Z + TZd;

    MatrixXd dSdq_qd = TZd;
    MatrixXd dSdq_qdd = T * Zdd;
    MatrixXd dSddq_qd = Td * Zd;

    VectorXd Zqdd = Z * qdd;
    VectorXd Zdqd = Zd * qd;

    MatrixXd I_theta(6, 6);
    I_theta.setZero();
    I_theta.block<3,3>(0,0).setIdentity();

    if (theta <= 1e-2) {
        for (int r = 0; r < 4; ++r) {
            for (int u = 0; u <= r; ++u) {
                MatrixXd adjomegap1(6,6), adjomegap2(6,6);
                if (u == 0)
                    adjomegap1 = MatrixXd::Identity(6, 6);
                else
                    adjomegap1 = adjomegap.block((u - 1) * 6, 0, 6, 6);

                if (u == r)
                    adjomegap2 = MatrixXd::Identity(6, 6);
                else
                    adjomegap2 = adjomegap.block((r - u) * 6, 0, 6, 6);

                dSdq_qd  -= f[r] * adjomegap1 * adj_xi(adjomegap2 * omegad) * Z;
                dSdq_qdd -= f[r] * adjomegap1 * adj_xi(adjomegap2 * Zqdd) * Z;
                dSddq_qd -= f[r] * adjomegap1 * adj_xi(adjomegap2 * Zdqd) * Z;
                dSddq_qd -= f[r] * adjomegap1 * adj_xi(adjomegap2 * omegad) * Zd;

                for (int p = 0; p < u; ++p) {
                    MatrixXd adj3(6,6), adj4(6,6);
                    if (p == 0)
                        adj3 = MatrixXd::Identity(6, 6);
                    else
                        adj3 = adjomegap.block((p - 1) * 6, 0, 6, 6);

                    if (p == u - 1)
                        adj4 = MatrixXd::Identity(6, 6);
                    else
                        adj4 = adjomegap.block((u - p - 1) * 6, 0, 6, 6);

                    dSddq_qd -= f[r] * adj3 * adj_xi(adj4 * adjomegapd.block(0, 0, 6, 6) * adjomegap2 * omegad) * Z;
                }

                for (int p = 0; p < r - u; ++p) {
                    MatrixXd adj3(6,6), adj4(6,6);
                    if (p == 0)
                        adj3 = MatrixXd::Identity(6, 6);
                    else
                        adj3 = adjomegap.block((p - 1) * 6, 0, 6, 6);

                    if (p == r - u - 1)
                        adj4 = MatrixXd::Identity(6, 6);
                    else
                        adj4 = adjomegap.block((r - u - p - 1) * 6, 0, 6, 6);

                    dSddq_qd -= f[r] * adjomegap1 * adjomegapd.block(0, 0, 6, 6) * adj3 * adj_xi(adj4 * omegad) * Z;
                }
            }
        }
    }
        else {
        for (int r = 0; r < 4; ++r) {
            MatrixXd Ar = adjomegap.block(r * 6, 0, 6, 6);
            MatrixXd Ard = adjomegapd.block(r * 6, 0, 6, 6);

            dSdq_qd += (1.0 / theta) * fd[r] * Ar * omegad * (omega.transpose() * I_theta) * Z;
            dSdq_qdd += (1.0 / theta) * fd[r] * Ar * Zqdd * (omega.transpose() * I_theta) * Z;

            dSddq_qd += (1.0 / theta) * fd[r] * Ar * Zdqd * (omega.transpose() * I_theta) * Z;
            dSddq_qd += (1.0 / theta) * (fdd[r] * thetad * Ar + fd[r] * Ard) * omegad * (omega.transpose() * I_theta) * Z;

            MatrixXd temp = (omegad.transpose() - (thetad / theta) * omega.transpose()) * I_theta * Z +
                            omega.transpose() * I_theta * Zd;

            dSddq_qd += (1.0 / theta) * fd[r] * Ar * omegad * temp;

            for (int u = 0; u <= r; ++u) {
                MatrixXd adjomegap1(6,6), adjomegap2(6,6);
                if (u == 0)
                    adjomegap1 = MatrixXd::Identity(6, 6);
                else
                    adjomegap1 = adjomegap.block((u - 1) * 6, 0, 6, 6);

                if (u == r)
                    adjomegap2 = MatrixXd::Identity(6, 6);
                else
                    adjomegap2 = adjomegap.block((r - u) * 6, 0, 6, 6);

                dSdq_qd  -= f[r] * adjomegap1 * adj_xi(adjomegap2 * omegad) * Z;
                dSdq_qdd -= f[r] * adjomegap1 * adj_xi(adjomegap2 * Zqdd) * Z;
                dSddq_qd -= f[r] * adjomegap1 * adj_xi(adjomegap2 * Zdqd) * Z;
                dSddq_qd -= fd[r] * thetad * adjomegap1 * adj_xi(adjomegap2 * omegad) * Z;
                dSddq_qd -= f[r] * adjomegap1 * adj_xi(adjomegap2 * omegad) * Zd;

                for (int p = 0; p < u; ++p) {
                    MatrixXd adj3(6,6), adj4(6,6);
                    if (p == 0)
                        adj3 = MatrixXd::Identity(6, 6);
                    else
                        adj3 = adjomegap.block((p - 1) * 6, 0, 6, 6);

                    if (p == u - 1)
                        adj4 = MatrixXd::Identity(6, 6);
                    else
                        adj4 = adjomegap.block((u - p - 1) * 6, 0, 6, 6);

                    dSddq_qd -= f[r] * adj3 * adj_xi(adj4 * adjomegapd.block(0, 0, 6, 6) * adjomegap2 * omegad) * Z;
                }

                for (int p = 0; p < r - u; ++p) {
                    MatrixXd adj3(6,6), adj4(6,6);
                    if (p == 0)
                        adj3 = MatrixXd::Identity(6, 6);
                    else
                        adj3 = adjomegap.block((p - 1) * 6, 0, 6, 6);

                    if (p == r - u - 1)
                        adj4 = MatrixXd::Identity(6, 6);
                    else
                        adj4 = adjomegap.block((r - u - p - 1) * 6, 0, 6, 6);

                    dSddq_qd -= f[r] * adjomegap1 * adjomegapd.block(0, 0, 6, 6) * adj3 * adj_xi(adj4 * omegad) * Z;
                }
            }
        }
    }



        // === Output Assignment ===
    plhs[0] = mxCreateDoubleMatrix(6, 1, mxREAL);  // omega
    std::copy(omega.data(), omega.data() + 6, mxGetPr(plhs[0]));

    plhs[1] = mxCreateDoubleMatrix(6, ndof, mxREAL);  // Z
    std::copy(Z.data(), Z.data() + 6 * ndof, mxGetPr(plhs[1]));

    plhs[2] = mxCreateDoubleMatrix(4, 4, mxREAL);  // g_h
    std::copy(g_h.data(), g_h.data() + 16, mxGetPr(plhs[2]));

    plhs[3] = mxCreateDoubleMatrix(6, 6, mxREAL);  // T
    std::copy(T.data(), T.data() + 36, mxGetPr(plhs[3]));

    plhs[4] = mxCreateDoubleMatrix(6, ndof, mxREAL);  // S
    std::copy(S.data(), S.data() + 6 * ndof, mxGetPr(plhs[4]));

    plhs[5] = mxCreateDoubleMatrix(6, ndof, mxREAL);  // Sd
    std::copy(Sd.data(), Sd.data() + 6 * ndof, mxGetPr(plhs[5]));

    plhs[6] = mxCreateDoubleMatrix(4, 1, mxREAL);  // f
    std::copy(f.data(), f.data() + 4, mxGetPr(plhs[6]));

    plhs[7] = mxCreateDoubleMatrix(4, 1, mxREAL);  // fd
    std::copy(fd.data(), fd.data() + 4, mxGetPr(plhs[7]));

    plhs[8] = mxCreateDoubleMatrix(24, 6, mxREAL);  // adjomegap
    std::copy(adjomegap.data(), adjomegap.data() + 24 * 6, mxGetPr(plhs[8]));

    plhs[9] = mxCreateDoubleMatrix(6, ndof, mxREAL);  // dSdq_qd
    std::copy(dSdq_qd.data(), dSdq_qd.data() + 6 * ndof, mxGetPr(plhs[9]));

    plhs[10] = mxCreateDoubleMatrix(6, ndof, mxREAL);  // dSdq_qdd
    std::copy(dSdq_qdd.data(), dSdq_qdd.data() + 6 * ndof, mxGetPr(plhs[10]));

    plhs[11] = mxCreateDoubleMatrix(6, ndof, mxREAL);  // dSddq_qd
    std::copy(dSddq_qd.data(), dSddq_qd.data() + 6 * ndof, mxGetPr(plhs[11]));
}

