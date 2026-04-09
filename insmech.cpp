#include"struction.h"

void insMech(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur)
{

    // perform velocity update, position updata and attitude update in sequence, irreversible order
    // 依次进行速度更新、位置更新、姿态更新, 不可调换顺序
    velUpdate(pvapre, pvacur, imupre, imucur);
    posUpdate(pvapre, pvacur, imupre, imucur);
    attUpdate(pvapre, pvacur, imupre, imucur);
}

void insMech(const NavState& laststate, NavState& navstate, const IMU& lastimu, const IMU& thisimu)
{

    PVA pvapre;
    PVA pvacur;
    pvapre.pos = laststate.pos;
    pvapre.vel = laststate.vel;
    pvapre.att.euler = laststate.att;
    pvapre.att.cbn = laststate.Cbn;
    pvapre.att.qbn = laststate.qbn;
    insMech(pvapre, pvacur, lastimu, thisimu);
    
    //update new value
    navstate.time = thisimu.time;
    navstate.pos = pvacur.pos;
    navstate.vel = pvacur.vel;
    navstate.qbn = pvacur.att.qbn;
    navstate.Cbn = pvacur.att.cbn;
    navstate.att = pvacur.att.euler;
    navstate.gyrbias = laststate.gyrbias;
    navstate.accbias = laststate.accbias;
    navstate.gyrscale = laststate.gyrscale;
    navstate.accscale = laststate.accscale;
    navstate.Rm = RM(navstate.pos(1));
    navstate.Rn = RN(navstate.pos(1));
    navstate.gravity = gravity(navstate.pos);
}

void InsMech(const NavState& laststate, NavState& navstate, const IMU& lastimu, const IMU& thisimu)
{
    double dt = thisimu.time - lastimu.time;
    Vector3d deltatheta_k_1 = lastimu.dtheta;
    Vector3d Delta_thetak = thisimu.dtheta;
    Vector3d deltav_k_1 = lastimu.dvel;
    Vector3d Delta_vk = thisimu.dvel;

    Vector3d r_half = laststate.pos;
    Vector3d v_half = laststate.vel;
    double Rm_half = laststate.Rm;
    double Rn_half = laststate.Rn;
    Quaterniond q_b_n_k_1 = laststate.qbn;
    Vector3d rk_1 = laststate.pos;
    Vector3d vk_1 = laststate.vel;
    double Gravity = laststate.gravity;

    double e_omega = WGS84_WIE;

    // 姿态更新
    Vector3d phi_k = Delta_thetak + 0.5 * deltatheta_k_1.cross(Delta_thetak) / 6.0;
    Quaterniond qbb = rotvec2quaternion(phi_k);

    Vector3d omega_ie_n_half(e_omega * cos(r_half(0)), 0, -e_omega * sin(r_half(0)));
    Vector3d omega_en_n_half(
        v_half(1) / (Rn_half + r_half(2)),
        -v_half(0) / (Rm_half + r_half(2)),
        -v_half(1) * tan(r_half(0)) / (Rn_half + r_half(2)));

    Vector3d zeta_k = (omega_ie_n_half + omega_en_n_half) * dt;
    Quaterniond qnn = rotvec2quaternion(-zeta_k);

    Quaterniond q_b_n_k = qnn * q_b_n_k_1 * qbb;
    q_b_n_k.normalize();
    Matrix3d Cb_n_tk = q_b_n_k.toRotationMatrix();

    // 速度更新
    Vector3d gl_n_half(0, 0, Gravity);
    Vector3d deltav_fk_bk_1 = Delta_vk + 0.5 * Delta_thetak.cross(Delta_vk) +
        (deltatheta_k_1.cross(Delta_vk) + deltav_k_1.cross(Delta_thetak)) / 12.0;

    Vector3d ksaik_1_k = (omega_en_n_half + omega_ie_n_half) * dt;
    Matrix3d Cb_n_tk_1 = q_b_n_k_1.toRotationMatrix();
    Vector3d deltav_fk_n = (Matrix3d::Identity() - 0.5 * skewSymmetric(ksaik_1_k)) * Cb_n_tk_1 * deltav_fk_bk_1;

    Vector3d deltavg_cor_k = (gl_n_half - (2 * omega_ie_n_half + omega_en_n_half).cross(v_half)) * dt;
    Vector3d vk = vk_1 + deltav_fk_n + deltavg_cor_k;

    // 位置更新
    Vector3d rk;
    rk(2) = rk_1(2) - 0.5 * (vk(2) + vk_1(2)) * dt;
    double mean_h = 0.5 * (rk(2) + rk_1(2));
    rk(0) = rk_1(0) + 0.5 * (vk_1(0) + vk(0)) / (RM(rk_1(0)) + mean_h) * dt;
    double mean_phi = 0.5 * (rk(0) + rk_1(0));
    rk(1) = rk_1(1) + 0.5 * (vk_1(1) + vk(1)) / ((RN(mean_phi) + mean_h) * cos(mean_phi)) * dt;

    // 更新导航状态
    navstate.time = thisimu.time;
    navstate.pos = rk;
    navstate.vel = vk;
    navstate.qbn = q_b_n_k;
    navstate.Cbn = q_b_n_k.toRotationMatrix();
    navstate.att = matrix2euler(navstate.Cbn);
    navstate.gyrbias = laststate.gyrbias;
    navstate.accbias = laststate.accbias;
    navstate.gyrscale = laststate.gyrscale;
    navstate.accscale = laststate.accscale;
    navstate.Rm = RM(navstate.pos(0));
    navstate.Rn = RN(navstate.pos(0));
    navstate.gravity = gravity(navstate.pos);
}

void velUpdate(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur)
{

    Eigen::Vector3d d_vfb, d_vfn, d_vgn, gl, midvel, midpos;
    Eigen::Vector3d temp1, temp2, temp3;
    Eigen::Matrix3d cnn, I33 = Eigen::Matrix3d::Identity();
    Eigen::Quaterniond qne, qee, qnn, qbb, q1, q2;

    // 计算地理参数，子午圈半径和卯酉圈半径，地球自转角速度投影到n系, n系相对于e系转动角速度投影到n系，重力值
    // calculate geographic parameters, Meridian and Mao unitary radii,
    // earth rotational angular velocity projected to n-frame,
    // rotational angular velocity of n-frame to e-frame projected to n-frame, and gravity
    Eigen::Vector2d rmrn = meridianPrimeVerticalRadius(pvapre.pos(0));
    Eigen::Vector3d wie_n, wen_n;
    wie_n << WGS84_WIE * cos(pvapre.pos[0]), 0, -WGS84_WIE * sin(pvapre.pos[0]);
    wen_n << pvapre.vel[1] / (rmrn[1] + pvapre.pos[2]), -pvapre.vel[0] / (rmrn[0] + pvapre.pos[2]),
        -pvapre.vel[1] * tan(pvapre.pos[0]) / (rmrn[1] + pvapre.pos[2]);
    double gravi = gravity(pvapre.pos);

    // 旋转效应和双子样划桨效应
    // rotational and sculling motion
    temp1 = imucur.dtheta.cross(imucur.dvel) / 2;
    temp2 = imupre.dtheta.cross(imucur.dvel) / 12;
    temp3 = imupre.dvel.cross(imucur.dtheta) / 12;

    // b系比力积分项
    // velocity increment due to the specific force
    d_vfb = imucur.dvel + temp1 + temp2 + temp3;

    // 比力积分项投影到n系
    // velocity increment dut to the specfic force projected to the n-frame
    temp1 = (wie_n + wen_n) * imucur.dt / 2;
    cnn = I33 - skewSymmetric(temp1);
    d_vfn = cnn * pvapre.att.cbn * d_vfb;

    // 计算重力/哥式积分项
    // velocity increment due to the gravity and Coriolis force
    gl << 0, 0, gravi;
    d_vgn = (gl - (2 * wie_n + wen_n).cross(pvapre.vel)) * imucur.dt;

    // 得到中间时刻速度
    // velocity at k-1/2
    midvel = pvapre.vel + (d_vfn + d_vgn) / 2;

    // 外推得到中间时刻位置
    // position extrapolation to k-1/2
    qnn = rotvec2quaternion(temp1);
    temp2 << 0, 0, -WGS84_WIE * imucur.dt / 2;
    qee = rotvec2quaternion(temp2);
    qne = getqne(pvapre.pos);
    qne = (qee * qne * qnn).normalized();
    midpos[2] = pvapre.pos[2] - midvel[2] * imucur.dt / 2;
    midpos = blh(qne, midpos[2]);

    // 重新计算中间时刻的rmrn, wie_e, wen_n
    // recompute rmrn, wie_n, and wen_n at k-1/2
    rmrn = meridianPrimeVerticalRadius(midpos[0]);
    wie_n << WGS84_WIE * cos(midpos[0]), 0, -WGS84_WIE * sin(midpos[0]);
    wen_n << midvel[1] / (rmrn[1] + midpos[2]), -midvel[0] / (rmrn[0] + midpos[2]),
        -midvel[1] * tan(midpos[0]) / (rmrn[1] + midpos[2]);

    // 重新计算n系下平均比力积分项
    // recompute d_vfn
    temp3 = (wie_n + wen_n) * imucur.dt / 2;
    cnn = I33 - skewSymmetric(temp3);
    d_vfn = cnn * pvapre.att.cbn * d_vfb;

    // 重新计算重力、哥式积分项
    // recompute d_vgn
    gl << 0, 0, gravity(midpos);
    d_vgn = (gl - (2 * wie_n + wen_n).cross(midvel)) * imucur.dt;

    // 速度更新完成
    // velocity update finish
    pvacur.vel = pvapre.vel + d_vfn + d_vgn;
}

void posUpdate(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur)
{

    Eigen::Vector3d temp1, temp2, midvel, midpos;
    Eigen::Quaterniond qne, qee, qnn;

    // 重新计算中间时刻的速度和位置
    // recompute velocity and position at k-1/2
    midvel = (pvacur.vel + pvapre.vel) / 2;
    midpos = pvapre.pos + DRi(pvapre.pos) * midvel * imucur.dt / 2;

    // 重新计算中间时刻地理参数
    // recompute rmrn, wie_n, wen_n at k-1/2
    Eigen::Vector2d rmrn;
    Eigen::Vector3d wie_n, wen_n;
    rmrn = meridianPrimeVerticalRadius(midpos[0]);
    wie_n << WGS84_WIE * cos(midpos[0]), 0, -WGS84_WIE * sin(midpos[0]);
    wen_n << midvel[1] / (rmrn[1] + midpos[2]), -midvel[0] / (rmrn[0] + midpos[2]),
        -midvel[1] * tan(midpos[0]) / (rmrn[1] + midpos[2]);

    // 重新计算 k时刻到k-1时刻 n系旋转矢量
    // recompute n-frame rotation vector (n(k) with respect to n(k-1)-frame)
    temp1 = (wie_n + wen_n) * imucur.dt;
    qnn = rotvec2quaternion(temp1);
    // e系转动等效旋转矢量 (k-1时刻k时刻，所以取负号)
    // e-frame rotation vector (e(k-1) with respect to e(k)-frame)
    temp2 << 0, 0, -WGS84_WIE * imucur.dt;
    qee = rotvec2quaternion(temp2);

    // 位置更新完成
    // position update finish
    qne = getqne(pvapre.pos);
    qne = (qee * qne * qnn).normalized();
    pvacur.pos[2] = pvapre.pos[2] - midvel[2] * imucur.dt;
    pvacur.pos = blh(qne, pvacur.pos[2]);
}

void attUpdate(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur)
{

    Eigen::Quaterniond qne_pre, qne_cur, qne_mid, qnn, qbb;
    Eigen::Vector3d temp1, midpos, midvel;

    // 重新计算中间时刻的速度和位置
    // recompute velocity and position at k-1/2
    midvel = (pvapre.vel + pvacur.vel) / 2;
    qne_pre = getqne(pvapre.pos);
    qne_cur = getqne(pvacur.pos);
    temp1 = quaternion2vector((qne_cur.inverse() * qne_pre).normalized());
    qne_mid = (qne_pre * rotvec2quaternion(temp1 / 2).inverse()).normalized();
    midpos[2] = (pvacur.pos[2] + pvapre.pos[2]) / 2;
    midpos = blh(qne_mid, midpos[2]);

    // 重新计算中间时刻地理参数
    // recompute rmrn, wie_n, wen_n at k-1/2
    Eigen::Vector2d rmrn;
    Eigen::Vector3d wie_n, wen_n;
    rmrn = meridianPrimeVerticalRadius(midpos[0]);
    wie_n << WGS84_WIE * cos(midpos[0]), 0, -WGS84_WIE * sin(midpos[0]);
    wen_n << midvel[1] / (rmrn[1] + midpos[2]), -midvel[0] / (rmrn[0] + midpos[2]),
        -midvel[1] * tan(midpos[0]) / (rmrn[1] + midpos[2]);

    // 计算n系的旋转四元数 k-1时刻到k时刻变换
    // n-frame rotation vector (n(k-1) with respect to n(k)-frame)
    temp1 = -(wie_n + wen_n) * imucur.dt;
    qnn = rotvec2quaternion(temp1);

    // 计算b系旋转四元数 补偿二阶圆锥误差
    // b-frame rotation vector (b(k) with respect to b(k-1)-frame)
    // compensate the second-order coning correction term.
    temp1 = imucur.dtheta + imupre.dtheta.cross(imucur.dtheta) / 12;
    qbb = rotvec2quaternion(temp1);

    // 姿态更新完成
    // attitude update finish
    pvacur.att.qbn = (qnn * pvapre.att.qbn * qbb).normalized();
    pvacur.att.cbn = quaternion2matrix(pvacur.att.qbn);
    pvacur.att.euler = matrix2euler(pvacur.att.cbn);
}