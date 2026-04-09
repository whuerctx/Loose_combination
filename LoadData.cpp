#include"struction.h"

// 读取 IMU文件
vector<IMU> LoadIMUData(const string& filepath)
{
    vector<IMU> imudata;
    ifstream fin(filepath);
    if (!fin.is_open())
    {
        cerr << "无法打开IMU文件: " << filepath << endl;
        return imudata;
    }

    string line;
    IMU imu;

    while (getline(fin, line))
    {
        if (parseLine(line, imu))
        {
            imudata.push_back(imu);
        }
    }

    fin.close();
    return imudata;
}

// 读取 GNSS 文件
vector<GNSS> LoadGNSSData(const string& filepath)
{
    vector<GNSS> gnss_data;
    ifstream infile(filepath);
    if (!infile.is_open())
    {
        cerr << "Cannot open GNSS file: " << filepath << endl;
        return gnss_data;
    }

    string line;

    // 跳过前两行标题
    getline(infile, line);
    getline(infile, line);

    while (getline(infile, line))
    {
        if (line.empty()) continue;

        stringstream ss(line);
        double time, x, y, z, ve, vn, vu, stde, stdn, stdu, stdve, stdvn, stdvu;
        ss >> time >> x >> y >> z >> ve >> vn >> vu >> stde >> stdn >> stdu >> stdve >> stdvn >> stdvu;

        GNSS gnss;
        gnss.time = time;

        Vector3d xyz(x, y, z);
        Vector3d blh;          // blh(0)=latitude(单位:度)，blh(1)=longitude(度)，blh(2)=height(米)
        XYZ2BLH(xyz, blh);

        gnss.pos = blh;

        // 将速度从 ENU 中的 VE/VN/VU → 北东地 VN/VE/VD
        gnss.vel(0) = vn;
        gnss.vel(1) = ve;
        gnss.vel(2) = -vu;  // 上方向为正，地为负

        gnss.posstd(0) = stdn;
        gnss.posstd(1) = stde;
        gnss.posstd(2) = stdu;

        gnss.velstd(0) = stdvn;
        gnss.velstd(1) = stdve;
        gnss.velstd(2) = stdvu;

        gnss_data.push_back(gnss);
    }

    infile.close();
    return gnss_data;
}