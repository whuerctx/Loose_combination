#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <Eigen/Dense>
#include <cmath>
#include"struction.h"

using namespace std;
using namespace Eigen;

// 将一行ASC数据转换为IMUData结构
bool parseLine(const string& raw_line, IMU & data)
{
    string line = raw_line;

    // 把 ';' 替换成 ','，统一分隔符
    for (auto& ch : line)
    {
        if (ch == ';') ch = ',';
    }

    stringstream ss(line);
    string token;
    vector<std::string> tokens;

    while (std::getline(ss, token, ','))
    {
        tokens.push_back(token);
    }

    // 检查是否包含足够字段，gyro_z 是第13个元素（tokens[13]）
    if (tokens.size() < 14) return false;

    try
    {
        double time = std::stod(tokens[6]);
        double dt = std::stod(tokens[6]) - data.time;
        if (data.time != 0.0)
        {
            data.dt = dt;
        }
        data.time = time;
        

        // 原始单位：LSB
        int acc_z = std::stoi(tokens[8]);
        int acc_y = -std::stoi(tokens[9]);
        int acc_x = std::stoi(tokens[10]);

        int gyro_z = std::stoi(tokens[11]);
        int gyro_y = -std::stoi(tokens[12]);

        // gyro_z字段末尾可能含有 *校验码，需要剔除
        size_t star_pos = tokens[13].find('*');
        std::string gyro_z_str = (star_pos != std::string::npos) ? tokens[13].substr(0, star_pos) : tokens[13];
        int gyro_x = std::stoi(gyro_z_str);

        // 转换单位：方向按右-前-上
        data.dvel << acc_y * ACC_SCALE,
            acc_x* ACC_SCALE,
            -acc_z* ACC_SCALE;

        data.dtheta << gyro_y * GYRO_SCALE,
            gyro_x* GYRO_SCALE,
            -gyro_z* GYRO_SCALE;

        return true;
    }
    catch (...)
    {
        return false;
    }
}

// 静态对准函数
Vector3d computeInitialEuler(const vector<IMU>& static_buffer,const double g,const double latitude)
{
    if (static_buffer.empty())
    {
        throw std::runtime_error("Empty IMU buffer.");
    }

    // 1. 平均加速度
    Vector3d f_b_mean = Eigen::Vector3d::Zero();
    Vector3d omega_ib_b_mean = Eigen::Vector3d::Zero();
    for (const auto& data : static_buffer)
    {
        f_b_mean += data.dvel;
        omega_ib_b_mean += data.dtheta;
    }
    f_b_mean /= (static_buffer.size()/125);
    omega_ib_b_mean /= (static_buffer.size()/125);

    // 得到 gn 和 ω_ie^n
    Vector3d g_n(0, 0, g);
    Vector3d omega_ie_n(WGS84_WIE * cos(latitude), 0, -WGS84_WIE * sin(latitude));

    // 得到 ω_ie^b 和 g^b
    Vector3d omega_ie_b = omega_ib_b_mean;
    Vector3d g_b = -f_b_mean;

    // 计算方向向量
    Vector3d v_g = g_n.normalized();
    Vector3d v_omega = (g_n.cross(omega_ie_n)).normalized();
    Vector3d v_gomega = ((g_n.cross(omega_ie_n)).cross(g_n)).normalized();

    Vector3d w_g = g_b.normalized();
    Vector3d w_omega = (g_b.cross(omega_ie_b)).normalized();
    Vector3d w_gomega = ((g_b.cross(omega_ie_b)).cross(g_b)).normalized();

    // 构造姿态矩阵
    Matrix3d v;
    v.col(0) = v_g;
    v.col(1) = v_omega;
    v.col(2) = v_gomega;
    Matrix3d w;
    w.col(0) = w_g;
    w.col(1) = w_omega;
    w.col(2) = w_gomega;

    Matrix3d C_b_n = v * w.transpose();

    Vector3d euler = matrix2euler(C_b_n);
    return euler*R2D; // 单位：度
}


int InitAlign(const string filename, Vector3d& euler)
{
    ifstream fin(filename);
    if (!fin.is_open())
    {
        cerr << "无法打开文件" << std::endl;
        return -1;
    }

    vector<IMU> static_buffer;
    string line;
    IMU data;
    while (getline(fin, line))
    {
        if (parseLine(line, data))
        {
            static_buffer.push_back(data);
        }
         if (static_buffer.size() >= STATIC_SAMPLE_COUNT) break;
    }

    fin.close();

    if (static_buffer.size() < STATIC_SAMPLE_COUNT)
    {
        cerr << "数据不足，只有 " << static_buffer.size() << " 条，无法完成静态对准" << std::endl;
        return -1;
    }

    Vector3d blh = { latitude0 * D2R, longitude0 *D2R, height0 };
    double g = gravity(blh);
    euler = computeInitialEuler(static_buffer, g, latitude0 * D2R);

    return 0;
}