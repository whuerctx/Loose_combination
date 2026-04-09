#include"struction.h"

void InsPropagate(NavState& navstate, const IMU& thisimu, double dt, KFState& kf, double corrtime)
{

    // Extract parameters
    Eigen::Vector3d pos = navstate.pos;
    Eigen::Vector3d vel = navstate.vel;
    Eigen::Matrix3d Cbn = navstate.Cbn;
    double Rm = navstate.Rm;
    double Rn = navstate.Rn;
    double gravity = navstate.gravity;

    // Earth rotation
    double e_omega = WGS84_WIE;
    Eigen::Vector3d omega_ib = thisimu.dtheta / dt;
    Eigen::Vector3d acce_ib = thisimu.dvel / dt;

    Eigen::Vector3d wie_n(
        e_omega * cos(pos(0)),
        0.0,
        -e_omega * sin(pos(0))
    );
    Eigen::Vector3d wen_n(
        vel(1) / (Rn + pos(2)),
        -vel(0) / (Rm + pos(2)),
        -vel(1) * tan(pos(0)) / (Rn + pos(2))
    );
    Eigen::Vector3d win_n = wie_n + wen_n;

    int RANK = kf.RANK;
    int NOISE_RANK = kf.NOISE_RANK;

    Eigen::MatrixXd F = Eigen::MatrixXd::Zero(RANK, RANK);
    Eigen::MatrixXd PHI = Eigen::MatrixXd::Identity(RANK, RANK);
    Eigen::MatrixXd G = Eigen::MatrixXd::Zero(RANK, NOISE_RANK);

    Eigen::Matrix3d frr, fvr, fvv, fphir, fphiv;
    frr <<
        -vel(2) / (Rm + pos(2)), 0, vel(0) / (Rm + pos(2)),
        vel(1)* tan(pos(0)) / (Rn + pos(2)), -(vel(2) + vel(0) * tan(pos(0))) / (Rn + pos(2)), vel(1) / (Rn + pos(2)),
        0, 0, 0;

    // fvr
    fvr.setZero();
    fvr(0, 0) = -2 * vel(1) * e_omega * std::cos(pos(0)) / (Rm + pos(2))
        - std::pow(vel(1), 2) / ((Rn + pos(2)) * (Rm + pos(2)) * std::pow(std::cos(pos(0)), 2));
    fvr(0, 2) = vel(0) * vel(2) / std::pow(Rm + pos(2), 2)
        - std::pow(vel(1), 2) * std::tan(pos(0)) / std::pow(Rn + pos(2), 2);

    fvr(1, 0) = 2 * e_omega * (vel(0) * std::cos(pos(0)) - vel(2) * std::sin(pos(0))) / (Rm + pos(2))
        + vel(0) * vel(1) / ((Rn + pos(2)) * (Rm + pos(2)) * std::pow(std::cos(pos(0)), 2));
    fvr(1, 2) = vel(1) * vel(2) / std::pow(Rn + pos(2), 2)
        + vel(0) * vel(1) * std::tan(pos(0)) / std::pow(Rn + pos(2), 2);

    fvr(2, 0) = 2 * vel(1) * e_omega * std::sin(pos(0)) / (Rm + pos(2));
    fvr(2, 2) = -std::pow(vel(1), 2) / std::pow(Rn + pos(2), 2)
        - std::pow(vel(0), 2) / std::pow(Rm + pos(2), 2)
        + 2 * gravity / (std::sqrt(Rm * Rn) + pos(2));

    // fvv
    fvv.setZero();
    fvv(0, 0) = vel(2) / (Rm + pos(2));
    fvv(0, 1) = -2 * e_omega * std::sin(pos(0)) - 2 * vel(1) * std::tan(pos(0)) / (Rn + pos(2));
    fvv(0, 2) = vel(0) / (Rm + pos(2));

    fvv(1, 0) = 2 * e_omega * std::sin(pos(0)) + vel(1) * std::tan(pos(0)) / (Rn + pos(2));
    fvv(1, 1) = (vel(2) + vel(0) * std::tan(pos(0))) / (Rn + pos(2));
    fvv(1, 2) = 2 * e_omega * std::cos(pos(0)) + vel(1) / (Rn + pos(2));

    fvv(2, 0) = -2 * vel(0) / (Rm + pos(2));
    fvv(2, 1) = -2 * e_omega * std::cos(pos(0)) - 2 * vel(1) / (Rn + pos(2));

    // fphir
    fphir.setZero();
    fphir(0, 0) = -e_omega * std::sin(pos(0)) / (Rm + pos(2));
    fphir(0, 2) = vel(1) / std::pow(Rn + pos(2), 2);
    fphir(1, 2) = -vel(0) / std::pow(Rm + pos(2), 2);
    fphir(2, 0) = -e_omega * std::cos(pos(0)) / (Rm + pos(2))
        - vel(1) / ((Rn + pos(2)) * (Rm + pos(2)) * std::pow(std::cos(pos(0)), 2));
    fphir(2, 2) = -vel(1) * std::tan(pos(0)) / std::pow(Rn + pos(2), 2);

    // fphiv
    fphiv.setZero();
    fphiv(0, 1) = 1 / (Rn + pos(2));
    fphiv(1, 0) = -1 / (Rm + pos(2));
    fphiv(2, 1) = -std::tan(pos(0)) / (Rn + pos(2));

    // Fill F
    F.block<3, 3>(0, 0) = frr;
    F.block<3, 3>(3, 0) = fvr;
    F.block<3, 3>(3, 3) = fvv;
    F.block<3, 3>(6, 0) = fphir;
    F.block<3, 3>(6, 3) = fphiv;
    F.block<3, 3>(0, 3) = Eigen::Matrix3d::Identity();

    F.block<3, 3>(3, 6) = skewSymmetric(Cbn * acce_ib);
    F.block<3, 3>(6, 6) = -skewSymmetric(win_n);
    F.block<3, 3>(6, 9) = -Cbn;
    F.block<3, 3>(3, 12) = Cbn;
    F.block<3, 3>(6, 15) = -Cbn * omega_ib.asDiagonal();
    F.block<3, 3>(3, 18) = Cbn * acce_ib.asDiagonal();

    for (int i = 0; i < 4; ++i) {
        F.block<3, 3>(9 + i * 3, 9 + i * 3) = (-1.0 / corrtime) * Eigen::Matrix3d::Identity();
    }

    // Discretize and compute Q
    PHI += F * dt;

    G.block<3, 3>(3, 0) = Cbn;
    G.block<3, 3>(6, 3) = Cbn;
    G.block<3, 3>(9, 6) = Eigen::Matrix3d::Identity();
    G.block<3, 3>(12, 9) = Eigen::Matrix3d::Identity();
    G.block<3, 3>(15, 12) = Eigen::Matrix3d::Identity();
    G.block<3, 3>(18, 15) = Eigen::Matrix3d::Identity();

    Eigen::MatrixXd Q = G * kf.Qc * G.transpose() * dt;
    kf.P = PHI * kf.P * PHI.transpose() + Q;
}