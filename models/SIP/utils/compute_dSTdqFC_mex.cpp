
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

MatrixXd coadjbar(const VectorXd& F) {
    MatrixXd C(6,6);
    C.setZero();
    Vector3d m = F.head(3);
    Vector3d f = F.tail(3);
    C.block<3,3>(0,0) = skew(m);
    C.block<3,3>(3,0) = skew(f);
    C.block<3,3>(3,3) = skew(m);
    return C;
}

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
    double h = mxGetScalar(prhs[0]);
    Map<const VectorXd> Omega(mxGetPr(prhs[1]), mxGetM(prhs[1]));
    Map<const MatrixXd> Phi_Z1(mxGetPr(prhs[2]), mxGetM(prhs[2]), mxGetN(prhs[2]));
    Map<const MatrixXd> Phi_Z2(mxGetPr(prhs[3]), mxGetM(prhs[3]), mxGetN(prhs[3]));
    Map<const MatrixXd> Z(mxGetPr(prhs[4]), mxGetM(prhs[4]), mxGetN(prhs[4]));
    Map<const MatrixXd> T(mxGetPr(prhs[5]), mxGetM(prhs[5]), mxGetN(prhs[5]));
    Map<const VectorXd> f(mxGetPr(prhs[6]), 4);
    Map<const VectorXd> fd(mxGetPr(prhs[7]), 4);
    Map<const MatrixXd> adjOmegap(mxGetPr(prhs[8]), 24, 6);
    Map<const VectorXd> F_C(mxGetPr(prhs[9]), mxGetM(prhs[9]));

    double theta = Omega.head(3).norm();
    MatrixXd dSTdq_FC = std::sqrt(3.0)/12.0 * h*h *
        (Phi_Z1.transpose() * coadjbar(T.transpose() * F_C) * Phi_Z2 -
         Phi_Z2.transpose() * coadjbar(T.transpose() * F_C) * Phi_Z1);

    MatrixXd coadjOmegap(24, 6);
    MatrixXd I_theta = MatrixXd::Zero(6, 6);
    I_theta.block<3,3>(0,0).setIdentity();

    if (theta <= 1e-2) {
        for (int r = 1; r <= 4; ++r) {
            coadjOmegap.block((r-1)*6, 0, 6, 6) = std::pow(-1, r) * adjOmegap.block((r-1)*6, 0, 6, 6).transpose();
            for (int u = 1; u <= r; ++u) {
                MatrixXd coadjOmegap1 = MatrixXd::Identity(6, 6);
                if (u > 1)
                    coadjOmegap1 = coadjOmegap.block((u - 2) * 6, 0, 6, 6);
                MatrixXd coadjOmegap2 = MatrixXd::Identity(6, 6);
                if (u < r)
                    coadjOmegap2 = coadjOmegap.block((r - u - 1) * 6, 0, 6, 6);
                dSTdq_FC += std::pow(-1, r) * f(r - 1) *
                    Z.transpose() * coadjOmegap1 * coadjbar(coadjOmegap2 * F_C) * Z;
            }
        }
    } else {
        for (int r = 1; r <= 4; ++r) {
            coadjOmegap.block((r-1)*6, 0, 6, 6) = std::pow(-1, r) * adjOmegap.block((r-1)*6, 0, 6, 6).transpose();
            dSTdq_FC += (1.0/theta) * fd(r - 1) *
                Z.transpose() * adjOmegap.block((r-1)*6, 0, 6, 6).transpose() *
                F_C * Omega.transpose() * I_theta * Z;

            for (int u = 1; u <= r; ++u) {
                MatrixXd coadjOmegap1 = MatrixXd::Identity(6, 6);
                if (u > 1)
                    coadjOmegap1 = coadjOmegap.block((u - 2) * 6, 0, 6, 6);
                MatrixXd coadjOmegap2 = MatrixXd::Identity(6, 6);
                if (u < r)
                    coadjOmegap2 = coadjOmegap.block((r - u - 1) * 6, 0, 6, 6);
                dSTdq_FC += std::pow(-1, r) * f(r - 1) *
                    Z.transpose() * coadjOmegap1 * coadjbar(coadjOmegap2 * F_C) * Z;
            }
        }
    }

    plhs[0] = mxCreateDoubleMatrix(Z.cols(), Z.cols(), mxREAL);
    std::copy(dSTdq_FC.data(), dSTdq_FC.data() + Z.cols() * Z.cols(), mxGetPr(plhs[0]));
}
