#include "struction.h"

KFState InitializeKF(const Config& cfg)
{
    KFState kf;
    kf.RANK = 21;
    kf.NOISE_RANK = 18;

    kf.P = MatrixXd::Zero(kf.RANK, kf.RANK);
    kf.Qc = MatrixXd::Zero(kf.NOISE_RANK, kf.NOISE_RANK);
    kf.x = VectorXd::Zero(kf.RANK);

    // Qc 对角线赋值
    kf.Qc.block<3, 3>(0, 0) = pow(cfg.accvrw, 2) * Matrix3d::Identity();
    kf.Qc.block<3, 3>(3, 3) = pow(cfg.gyrarw, 2) * Matrix3d::Identity();
    kf.Qc.block<3, 3>(6, 6) = 2 * pow(cfg.gyrbiasstd, 2) / cfg.corrtime * Matrix3d::Identity();
    kf.Qc.block<3, 3>(9, 9) = 2 * pow(cfg.accbiasstd, 2) / cfg.corrtime * Matrix3d::Identity();
    kf.Qc.block<3, 3>(12, 12) = 2 * pow(cfg.gyrscalestd, 2) / cfg.corrtime * Matrix3d::Identity();
    kf.Qc.block<3, 3>(15, 15) = 2 * pow(cfg.accscalestd, 2) / cfg.corrtime * Matrix3d::Identity();

    // P0 对角线赋值
    kf.P.block<3, 3>(0, 0) = cfg.initposstd.array().square().matrix().asDiagonal();
    kf.P.block<3, 3>(3, 3) = cfg.initvelstd.array().square().matrix().asDiagonal();
    kf.P.block<3, 3>(6, 6) = cfg.initattstd.array().square().matrix().asDiagonal();
    kf.P.block<3, 3>(9, 9) = cfg.initgyrbiasstd.array().square().matrix().asDiagonal();
    kf.P.block<3, 3>(12, 12) = cfg.initaccbiasstd.array().square().matrix().asDiagonal();
    kf.P.block<3, 3>(15, 15) = cfg.initgyrscalestd.array().square().matrix().asDiagonal();
    kf.P.block<3, 3>(18, 18) = cfg.initaccscalestd.array().square().matrix().asDiagonal();

    return kf;
}

NavState InitializeNavState(const Config& cfg)
{
    NavState navstate;
    navstate.time = cfg.starttime;
    navstate.pos = cfg.initpos;
    navstate.vel = cfg.initvel;
    navstate.att = cfg.initatt;

    navstate.Cbn = euler2matrix(cfg.initatt);

    navstate.qbn = euler2quaternion(cfg.initatt);

    navstate.gyrbias = cfg.initgyrbias;
    navstate.accbias = cfg.initaccbias;
    navstate.gyrscale = cfg.initgyrscale;
    navstate.accscale = cfg.initaccscale;

    // 这里假设你有计算子午圈和卯酉圈半径的函数 getRm() 和 getRn()
    navstate.Rm = RM(cfg.initpos(0));
    navstate.Rn = RN(cfg.initpos(0));

    // 计算重力加速度
    navstate.gravity = gravity(cfg.initpos);

    return navstate;
}
