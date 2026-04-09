#include<iostream>
#include<Eigen\dense>
#include"struction.h"
using namespace std;
using namespace Eigen;

vector<pair<double, double>> computeAllanVariance(const vector<double>& data, double dt, const vector<int>& m_values)
{
    vector<pair<double, double>> result;
    int N = data.size();

    for (int m : m_values)
    {
        int k = N / (2 * m);
        if (k < 1) continue;

        vector<double> avg(k);
        for (int i = 0; i < k; ++i)
        {
            double sum1 = 0, sum2 = 0;
            for (int j = 0; j < m; ++j)
            {
                sum1 += data[i * 2 * m + j];
                sum2 += data[i * 2 * m + j + m];
            }
            avg[i] = (sum2 - sum1) / m;
        }

        double sum = 0;
        for (int i = 0; i < k; ++i)
        {
            sum += avg[i] * avg[i];
        }
        double sigma2 = sum / (2.0 * k);
        double tau = m * dt;
        result.emplace_back(tau, sqrt(sigma2));
    }

    return result;
}

inline double log10_safe(double x)
{
    return (x > 0) ? log10(x) : -300.0;
}

double estimateARW(const vector<pair<double, double>>& allan)
{
    int N = min(5, (int)allan.size());

    double sum_x = 0, sum_y = 0, sum_xx = 0, sum_xy = 0;
    for (int i = 0; i < N; ++i)
    {
        double x = log10_safe(allan[i].first);
        double y = log10_safe(allan[i].second);
        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
    }

    double slope = (N * sum_xy - sum_x * sum_y) / (N * sum_xx - sum_x * sum_x);
    double intercept = (sum_y - slope * sum_x) / N;

    double arw = pow(10, intercept);
    return arw * sqrt(3600); // rad/sqrt(s) to deg/sqrt(hr)
}

double estimateBiasInstability(const vector<pair<double, double>>& allan)
{
    double min_sigma = 1e9;
    for (const auto& p : allan)
    {
        if (p.second < min_sigma)
            min_sigma = p.second;
    }

    double bias_instability = min_sigma * sqrt(2 * log(2));
    return bias_instability * (180.0 / M_PI) * 3600;  // rad → deg/hr
}

void EstimateBiases(const vector<IMU>& imu_data, Vector3d& gyro_bias, Vector3d& acc_bias)
{
    gyro_bias.setZero();
    acc_bias.setZero();
    for (const auto& imu : imu_data) {
        gyro_bias += imu.dtheta / imu.dt;
        acc_bias += imu.dvel / imu.dt;
    }
    gyro_bias /= imu_data.size();
    acc_bias /= imu_data.size();

    // Remove gravity along Z direction
    double gravity = acc_bias.norm();
    acc_bias -= acc_bias.normalized() * 9.7935978471906235;
}

int Allan(const string filename)
{

    ifstream fin(filename);
    if (!fin.is_open())
    {
        cerr << "无法打开文件" << std::endl;
        return -1;
    }

    vector<IMU> data;
    string line;
    IMU temp;
    while (getline(fin, line))
    {
        if (parseLine(line, temp))
        {
            data.push_back(temp);
        }
    }

    fin.close();

    vector<double> gx, gy, gz;
    for (const auto& imu : data)
    {
        gx.push_back(imu.dtheta[0]);
        gy.push_back(imu.dtheta[1]);
        gz.push_back(imu.dtheta[2]);
    }

    double dt = 0.008;
    vector<int> m_values = { 1,2,4,8,16,32,64,128,256,512 };

    auto allanX = computeAllanVariance(gx, dt, m_values);
    auto allanY = computeAllanVariance(gy, dt, m_values);
    auto allanZ = computeAllanVariance(gz, dt, m_values);

    double arwX = estimateARW(allanX);
    double arwY = estimateARW(allanY);
    double arwZ = estimateARW(allanZ);

    double biasX = estimateBiasInstability(allanX);
    double biasY = estimateBiasInstability(allanY);
    double biasZ = estimateBiasInstability(allanZ);

    cout << fixed << setprecision(8);
    cout << "ARW (deg/√hr):\n";
    cout << "  X: " << arwX << "\n";
    cout << "  Y: " << arwY << "\n";
    cout << "  Z: " << arwZ << "\n";
    cout << "Bias Instability (deg/hr):\n";
    cout << "  X: " << biasX << "\n";
    cout << "  Y: " << biasY << "\n";
    cout << "  Z: " << biasZ << "\n";


    Vector3d gyro_bias, acc_bias;
    EstimateBiases(data, gyro_bias, acc_bias);

    cout << "Estimated Gyro Bias (rad/s): " << gyro_bias.transpose() << endl;
    cout << "Estimated Accel Bias (m/s^2): " << acc_bias.transpose() << endl;

    return 0;
}
