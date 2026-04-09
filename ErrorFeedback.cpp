#include"struction.h"

void ErrorFeedback(KFState& kf, NavState& navstate)
{
    // 1. Position correction
    Matrix3d DR;
    DR << navstate.Rm + navstate.pos(2), 0, 0,
        0, (navstate.Rn + navstate.pos(2))* cos(navstate.pos(0)), 0,
        0, 0, -1;
    Matrix3d DR_inv = DR.inverse();
    navstate.pos -= DR_inv * kf.x.segment<3>(0); // 1:3 -> position

    // 2. Velocity correction
    navstate.vel -= kf.x.segment<3>(3); // 4:6 -> velocity

    // 3. Attitude correction using quaternion (Rotvec -> Quaternion)
    Vector3d dtheta = kf.x.segment<3>(6); // 7:9 -> attitude error
    Quaterniond dq = rotvec2quaternion(dtheta); //
    navstate.qbn = dq * navstate.qbn;
    navstate.qbn.normalize();
    navstate.Cbn = navstate.qbn.toRotationMatrix(); // 更新方向余弦矩阵
    navstate.att = matrix2euler(navstate.Cbn);        // 更新欧拉角

    // 4. IMU bias & scale correction
    navstate.gyrbias += kf.x.segment<3>(9);  // 10:12
    navstate.accbias += kf.x.segment<3>(12); // 13:15
    navstate.gyrscale += kf.x.segment<3>(15); // 16:18
    navstate.accscale += kf.x.segment<3>(18); // 19:21

    // 5. Update Earth model parameters
    navstate.Rm = RM(navstate.pos(0));                        // 纬度
    navstate.Rn = RN(navstate.pos(0));                        // 自定义函数，需定义
    navstate.gravity = gravity(navstate.pos); // 纬度 & 高度

    // 6. Reset Kalman state vector
    kf.x.setZero();
}
