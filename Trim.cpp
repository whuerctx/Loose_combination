#include"struction.h"

// 针对IMU数据剪裁
vector<IMU> TrimDataByTime(const vector<IMU>& data, double starttime, double endtime)
{
    vector<IMU> trimmed;
    for (const auto& item : data)
    {
        if (item.time >= starttime && item.time <= endtime)
            trimmed.push_back(item);
    }
    return trimmed;
}

// 针对GNSS数据剪裁
vector<GNSS> TrimDataByTime(const vector<GNSS>& data, double starttime, double endtime)
{
    vector<GNSS> trimmed;
    for (const auto& item : data)
    {
        if (item.time >= starttime && item.time <= endtime)
            trimmed.push_back(item);
    }
    return trimmed;
}
