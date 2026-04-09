#include"struction.h"

void SaveNavResult(std::ofstream& navfp, std::ofstream& imuerrfp, std::ofstream& stdfp, const NavState& navstate, const KFState& kf)
{
    // 设置输出精度格式
    navfp << std::fixed << std::setprecision(6);
    imuerrfp << std::fixed << std::setprecision(6);
    stdfp << std::fixed << std::setprecision(6);

    // 1. 写入导航解结果 nav
    navfp << std::setw(2) << 0 << " "
        << std::setw(12) << navstate.time << " "
        << std::setprecision(8)
        << std::setw(12) << navstate.pos(0) * R2D << " "
        << std::setw(12) << navstate.pos(1) * R2D << " "
        << std::setprecision(4)
        << std::setw(8) << navstate.pos(2) << " "
        << std::setw(8) << navstate.vel(0) << " "
        << std::setw(8) << navstate.vel(1) << " "
        << std::setw(8) << navstate.vel(2) << " "
        << std::setw(8) << navstate.att(0) * R2D << " "
        << std::setw(8) << navstate.att(1) * R2D << " "
        << std::setw(8) << navstate.att(2) * R2D << "\n";

    // 2. 写入IMU误差
    imuerrfp << std::setw(12) << navstate.time << " "
        << std::setw(8) << navstate.gyrbias(0) * R2D * 3600 << " "
        << std::setw(8) << navstate.gyrbias(1) * R2D * 3600 << " "
        << std::setw(8) << navstate.gyrbias(2) * R2D * 3600 << " "
        << std::setw(8) << navstate.accbias(0) * 1e5 << " "
        << std::setw(8) << navstate.accbias(1) * 1e5 << " "
        << std::setw(8) << navstate.accbias(2) * 1e5 << " "
        << std::setw(8) << navstate.gyrscale(0) * 1e6 << " "
        << std::setw(8) << navstate.gyrscale(1) * 1e6 << " "
        << std::setw(8) << navstate.gyrscale(2) * 1e6 << " "
        << std::setw(8) << navstate.accscale(0) * 1e6 << " "
        << std::setw(8) << navstate.accscale(1) * 1e6 << " "
        << std::setw(8) << navstate.accscale(2) * 1e6 << "\n";

    // 3. 写入状态标准差
    stdfp << std::setw(12) << navstate.time;

    for (int i = 0; i < kf.RANK; ++i)
    {
        double std_i = std::sqrt(kf.P(i, i));
        if (i >= 7 && i <= 9) {            // 姿态角 -> deg
            std_i *= R2D;
        }
        else if (i >= 10 && i <= 12) {   // 陀螺零偏 -> deg/h
            std_i *= R2D * 3600;
        }
        else if (i >= 13 && i <= 15) {   // 加计零偏 -> 1e-5 m/s²
            std_i *= 1e5;
        }
        else if (i >= 16 && i <= 20) {   // 比例因子 -> 1e-6
            std_i *= 1e6;
        }

        stdfp << " " << std::setw(8) << std::setprecision(6) << std_i;
    }
    stdfp << "\n";
}