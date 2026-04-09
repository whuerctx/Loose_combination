#pragma once
#include <Eigen/Dense>
#include <iostream>
#include <sstream>
#include <fstream>
#include <vector>
#include <array>
#include <iomanip>
#include <cmath>
using namespace Eigen;
using namespace std;


//角度
const double M_PI = 3.14159265358979323;
const double D2R = (M_PI / 180.0);
const double R2D = (180.0 / M_PI);

//地球
/* WGS84椭球模型参数
   NOTE:如果使用其他椭球模型需要修改椭球参数 */
const double WGS84_WIE = 7.2921151467E-5;       /* 地球自转角速度*/
const double WGS84_F = 0.0033528106647474805; /* 扁率 */
const double WGS84_RA = 6378137.0000000000;    /* 长半轴a */
const double WGS84_RB = 6356752.3142451793;    /* 短半轴b */
const double WGS84_GM0 = 398600441800000.00;    /* 地球引力常数 */
const double WGS84_E1 = 0.0066943799901413156; /* 第一偏心率平方 */
const double WGS84_E2 = 0.0067394967422764341; /* 第二偏心率平方 */

/***************************      配置信息   *******************************/

const int STATIC_SAMPLE_COUNT = 30000; // 125Hz * 60s * 4min
// IMU比例因子
const double ACC_SCALE = 2.99275207519531e-08;      // m/s/LSB
const double GYRO_SCALE = 2.414160625e-07 * D2R; // rad/LSB

//初始位置姿态
const double latitude0 = 30.530343911656;//单位：度
const double longitude0 = 114.355111055181;//单位：度
const double height0 = 21.98488;
const double roll0 = 2.101129628422;//1.207790;// 2.101129628422;
const double pitch0 = 0.387612127855;//0.793283;// 0.387612127855;
const double yaw0 = 0.0;


//角度随机游走ARW(deg / √hr)
const double ARWX = 0.00001136;
const double ARWY = 0.00001492;
const double ARWZ = 0.00002121;

//零偏不稳定性Bias Instability(deg / hr)
const double BiasInstabilityX = 0.03298473;
const double BiasInstabilityY = 0.04061142;
const double BiasInstabilityZ = 0.03272594;


// 配置结构体
struct Config
{
    // 文件路径
    string imufilepath = "ReceivedTofile-COM4-2025_5_14_16-03-05.ASC";
    string gnssfilepath = "Rover_20250514.pos";
    string outputfolder = "result";

    // 使用标志
    bool usegnssvel = true;

    // 起止时间 [秒]
    double starttime = 288204.197084630;
    double endtime = 1e20;

    // 初始值
    Vector3d initpos = { 30.530343911656 * D2R, 114.355111055181 * D2R, 21.98488 }; // [rad, rad, m]
    Vector3d initvel = { 0.0, 0.0, 0.0 }; // [m/s]
    Vector3d initatt = { 2.101129628422 * D2R, 0.387612127855 * D2R, 0.0 * D2R }; // [rad]

    // 初始标准差
    Vector3d initposstd = { 0.5, 0.5, 1.0 }; // [m]
    Vector3d initvelstd = { 0.1, 0.1, 0.1 }; // [m/s]
    Vector3d initattstd = { 0.5 * D2R, 0.5 * D2R, 1.0 * D2R }; // [rad]

    // 初始误差：零偏、比例因子
    Vector3d initgyrbias = { 0.00034946, 0.00128239, -0.00092655 }; // [rad/s]
    Vector3d initaccbias = { 0.00020500, 0.00000992, -0.01165537 }; // [m/s²]
    Vector3d initgyrscale = { 1e-6, 1e-6, 1e-6 };    // [1]
    Vector3d initaccscale = { 1e-6, 1e-6, 1e-6 };    // [1]
    
    Vector3d initgyrbiasstd = { 0.1, 0.1, 0.1 };    // [rad/s]
    Vector3d initaccbiasstd = { 0.1, 0.1, 0.1 };   // [m/s²]
    Vector3d initgyrscalestd = { 0.1, 0.1, 0.1 }; //{ 0.65e-6, 0.06e-6, 0.75e-6 };              // [1]
    Vector3d initaccscalestd = { 0.1, 0.1, 0.1 }; //{ 32.1e-6, 12.6e-6, 104.9e-6 };             // [1]

    // 噪声
    double gyrarw = 0.1 * D2R / 60.0;          // [rad/s/√Hz]
    double accvrw = 0.1 / 60.0;                // [m/s/√Hz]
    double gyrbiasstd = 0.1 * D2R / 3600.0;   // [rad/s]
    double accbiasstd = 0.1;                       // [m/s²]
    double gyrscalestd = 0.1;                   // [1]
    double accscalestd = 0.1;                   // [1]

    double corrtime = 3600.0; // [s]

    // 安装参数
    Vector3d antlever = { -0.015, -0.167, -0.066 };          // [m]
    Vector3d installangle = { 0.0 * D2R, 0.0 * D2R, 0.0 * D2R }; // [rad]

    // 观测噪声
    Vector3d odonhc_measnoise = { 0.1, 0.1, 0.1 };      // [m/s]
};

//卡尔曼滤波器
struct KFState
{
    int RANK;
    int NOISE_RANK;
    MatrixXd P;    // 状态协方差矩阵
    MatrixXd Qc;   // 噪声协方差矩阵
    VectorXd x;    // 状态向量
};

//导航状态
struct NavState
{
    double time;
    Vector3d pos;      // 位置 (rad, rad, m)
    Vector3d vel;      // 速度 (m/s)
    Vector3d att;      // 姿态角 (rad)
    Matrix3d Cbn;      // 方向余弦矩阵
    Quaterniond qbn;   // 四元数
    Vector3d gyrbias;  // 陀螺零偏
    Vector3d accbias;  // 加速度计零偏
    Vector3d gyrscale; // 陀螺比例因子误差
    Vector3d accscale; // 加速度计比例因子误差
    double Rm;         // 子午圈曲率半径
    double Rn;         // 卯酉圈曲率半径
    double gravity;    // 重力加速度
};




struct Attitude
{
    Eigen::Quaterniond qbn;
    Eigen::Matrix3d cbn;
    Eigen::Vector3d euler;
};

struct PVA
{
    Eigen::Vector3d pos;
    Eigen::Vector3d vel;
    Attitude att;
};

struct IMU
{
    double time;
    double dt;

    Vector3d dtheta; // rad
    Vector3d dvel;   // m/s
    IMU()
    {
        time = 0.0;
        dt = 0.008;
    }
};

struct GNSS
{
    double time;      // 秒
    Vector3d pos;
    Vector3d vel;
    Vector3d posstd;
    Vector3d velstd;
    GNSS()
    {
        posstd(0) = 0.001;
        posstd(1) = 0.001;
        posstd(2) = 0.002;
        velstd(0) = 0.0003;
        velstd(1) = 0.0003;
        velstd(2) = 0.0006;
    }
};

//地球
double gravity(const Vector3d& blh);
Vector2d meridianPrimeVerticalRadius(double lat);
double RM(double lat);
double RN(double lat);
Quaterniond getqne(const Vector3d& blh);
Matrix3d DRi(const Vector3d& blh);
void XYZ2BLH(const Vector3d& xyz, Vector3d& blh);

//读取数据
vector<IMU> LoadIMUData(const string& filepath);
vector<GNSS> LoadGNSSData(const string& filepath);

//Allan方差计算
vector<pair<double, double>> computeAllanVariance(const vector<double>& data, double dt, const vector<int>& m_values);
inline double log10_safe(double x);
double estimateARW(const vector<pair<double, double>>& allan);
double estimateBiasInstability(const vector<pair<double, double>>& allan);
int Allan(const string filename);
void EstimateBiases(const vector<IMU>& imu_data, Vector3d& gyro_bias, Vector3d& acc_bias);

//初对准
bool parseLine(const string& raw_line, IMU& data);
Vector3d computeInitialEuler(const vector<IMU>& static_buffer, const double g, const double latitude);
int InitAlign(const string filename, Vector3d& euler);

//INSMECH
void insMech(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur);
void velUpdate(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur);
void posUpdate(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur);
void attUpdate(const PVA& pvapre, PVA& pvacur, const IMU& imupre, const IMU& imucur);

//纯惯导
int pureimu(const string filename);

//转换
Matrix3d euler2matrix(const Vector3d& euler);
Quaterniond euler2quaternion(const Vector3d& euler);
Matrix3d quaternion2matrix(const Quaterniond& quaternion);
Vector3d quaternion2euler(const Quaterniond& quaternion);
Vector3d quaternion2vector(const Quaterniond& quaternion);
Vector3d blh(const Quaterniond& qne, double height);
Vector3d matrix2euler(const Eigen::Matrix3d& dcm);
Quaterniond rotvec2quaternion(const Vector3d& rotvec);
Matrix3d skewSymmetric(const Vector3d& vector);


//GNSSINS
//插值函数
bool interpolate(const IMU& lastimu, const IMU& thisimu, double intertime, IMU& firstimu, IMU& secondimu);

//数据剪裁
vector<IMU> TrimDataByTime(const vector<IMU>& data, double starttime, double endtime);
vector<GNSS> TrimDataByTime(const vector<GNSS>& data, double starttime, double endtime);

//初始化
KFState InitializeKF(const Config& cfg);
NavState InitializeNavState(const Config& cfg);

//GNSS更新
void GNSSUpdate(NavState& navstate, const GNSS& gnssdata, KFState& kf, const Vector3d& antlever, bool usegnssvel, const IMU& thisimu, double dt);

//误差补偿
void ErrorFeedback(KFState& kf, NavState& navstate);

//INSMECH
void insMech(const NavState& laststate, NavState& navstate, const IMU& lastimu, const IMU& thisimu);
void InsMech(const NavState& laststate, NavState& navstate, const IMU& lastimu, const IMU& thisimu);

//状态更新
void InsPropagate(NavState& navstate, const IMU& thisimu, double dt, KFState& kf, double corrtime);

//保存结果
void SaveNavResult(std::ofstream& navfp, std::ofstream& imuerrfp, std::ofstream& stdfp, const NavState& navstate, const KFState& kf);

//组合导航总函数
int gnssins();
