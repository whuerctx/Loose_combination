#include"struction.h"

void GNSSUpdate(NavState& navstate,const GNSS& gnssdata, KFState & kf,const Vector3d& antlever,bool usegnssvel,const IMU& thisimu, double dt)
{
    const double omega_e = 7.292115e-5;

    // -----------------------
    // GNSS位置更新
    // -----------------------
    Vector3d gnssposstd = gnssdata.posstd;
   
    // 计算量测残差
    Matrix3d DR = Matrix3d::Zero();
    DR(0, 0) = navstate.Rm + navstate.pos(2);
    DR(1, 1) = (navstate.Rn + navstate.pos(2)) * std::cos(navstate.pos(0));
    DR(2, 2) = -1.0;

    Vector3d Z = DR * (navstate.pos - gnssdata.pos) + navstate.Cbn * antlever;

    // H, R矩阵
    Matrix3d R = gnssposstd.array().square().matrix().asDiagonal();
    MatrixXd H = MatrixXd::Zero(3, kf.RANK);
    H.block<3, 3>(0, 0) = Matrix3d::Identity();
    H.block<3, 3>(0, 6) = skewSymmetric(navstate.Cbn * antlever);

    // 卡尔曼更新
    MatrixXd K = kf.P * H.transpose() * (H * kf.P * H.transpose() + R).inverse();
    kf.x += K * (Z - H * kf.x);
    MatrixXd I = MatrixXd::Identity(kf.RANK, kf.RANK);
    kf.P = (I - K * H) * kf.P * (I - K * H).transpose() + K * R * K.transpose();
    
    // -----------------------
    // GNSS速度更新
    // -----------------------
    if (usegnssvel)
    {
        Vector3d gnssvelstd = gnssdata.velstd;  
        // 地球自转与导航旋转角速度
        Vector3d omega_ie_n(omega_e * std::cos(navstate.pos(0)), 0, -omega_e * std::sin(navstate.pos(0)));
        Vector3d omega_en_n;
        omega_en_n(0) = navstate.vel(1) / (navstate.Rn + navstate.pos(2));
        omega_en_n(1) = -navstate.vel(0) / (navstate.Rm + navstate.pos(2));
        omega_en_n(2) = -navstate.vel(1) * std::tan(navstate.pos(0)) / (navstate.Rn + navstate.pos(2));
        Vector3d omega_in_n = omega_ie_n + omega_en_n;
        Vector3d omega_ib_b = thisimu.dtheta / dt;

        // 量测残差
        Vector3d Z_v = navstate.vel
            - gnssdata.vel
            - skewSymmetric(omega_in_n) * skewSymmetric(navstate.Cbn * antlever) * kf.x.segment<3>(6)
            - navstate.Cbn * skewSymmetric(antlever) * skewSymmetric(omega_ib_b) * kf.x.segment<3>(6)
            - navstate.Cbn * skewSymmetric(antlever) * navstate.gyrbias;

        Matrix3d R_v = gnssvelstd.array().square().matrix().asDiagonal();
        MatrixXd H_v = MatrixXd::Zero(3, kf.RANK);

        H_v.block<3, 3>(0, 3) = Matrix3d::Identity();
        H_v.block<3, 3>(0, 6) = -skewSymmetric(omega_in_n) * skewSymmetric(navstate.Cbn * antlever)
                - skewSymmetric(navstate.Cbn * (skewSymmetric(antlever) * navstate.gyrbias));
        H_v.block<3, 3>(0, 9) = -navstate.Cbn * skewSymmetric(antlever);
        H_v.block<3, 3>(0, 15) = -navstate.Cbn * navstate.gyrbias.asDiagonal();

        MatrixXd K_v = kf.P * H_v.transpose() * (H_v * kf.P * H_v.transpose() + R_v).inverse();
        kf.x += K_v * (Z_v - H_v * kf.x);
        MatrixXd I = MatrixXd::Identity(kf.RANK, kf.RANK);
        kf.P = (I - K_v * H_v) * kf.P * (I - K_v * H_v).transpose() + K_v * R_v * K_v.transpose();
    }
}
