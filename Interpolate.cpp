#include"struction.h"

// 插值函数
bool interpolate(const IMU& lastimu, const IMU& thisimu, double intertime, IMU& firstimu, IMU& secondimu)
{
    if (intertime >= lastimu.time + 0.001 && intertime <= thisimu.time - 0.001)
    {
        double lambda = (intertime - lastimu.time) / (thisimu.time - lastimu.time);

        // 插值第一个IMU数据
        firstimu.time = intertime;
        firstimu.dtheta = thisimu.dtheta * lambda;
        firstimu.dvel = thisimu.dvel * lambda;

        // 插值第二个IMU数据
        secondimu.time = thisimu.time;
        secondimu.dtheta = thisimu.dtheta * (1.0 - lambda);
        secondimu.dvel = thisimu.dvel * (1.0 - lambda);

        return true;
    }
    else
    {
        return false; // 插值时间不在允许范围内
    }
}