#include"struction.h"

int gnssins()
{
    // 初始化参数与配置
    Config cfg;

    // 加载IMU数据
    vector<IMU> imudata = LoadIMUData(cfg.imufilepath);
    double imustarttime = imudata.front().time;
    double imuendtime = imudata.back().time;

    // 加载GNSS数据
    vector<GNSS> gnssdata = LoadGNSSData(cfg.gnssfilepath);

    // 弧度转换（度 -> 弧度）
    for (auto& gnss : gnssdata)
    {
        gnss.pos(0) *= D2R;
        gnss.pos(1) *= D2R;
    }

    // 检查是否有足够的GNSS速度字段
    if (gnssdata.empty())
    {
        cfg.usegnssvel = false;
    }
    double gnssstarttime = gnssdata.front().time;
    double gnssendtime = gnssdata.back().time;

    // 输出路径设置
    string navpath = cfg.outputfolder + "_NavResult";
    if (cfg.usegnssvel) navpath += "_GNSSVEL";
    navpath += ".txt";

    ofstream navfp(navpath);
    ofstream imuerrfp(cfg.outputfolder + "_ImuError.txt");
    ofstream stdfp(cfg.outputfolder + "_NavSTD.txt");

    // 处理时间段
    cfg.starttime = max(cfg.starttime, max(imustarttime, gnssstarttime));
    cfg.endtime = min(imuendtime, gnssendtime);

    // 数据剪裁
    imudata = TrimDataByTime(imudata, cfg.starttime, cfg.endtime);
    gnssdata = TrimDataByTime(gnssdata, cfg.starttime, cfg.endtime);

    std::cout << "Start GNSS/INS Processing!" << endl;

    // 初始化滤波器
    KFState kf = InitializeKF(cfg);
    NavState navstate = InitializeNavState(cfg);
    NavState laststate = navstate;

    // 初始 IMU 记录
    IMU lastimu = imudata[0];
    IMU thisimu = imudata[0];
    double imudt = thisimu.time - lastimu.time;

    // GNSS初始索引
    size_t gnssindex = 0;
    while (gnssdata[gnssindex].time < thisimu.time)
    {
        gnssindex += 1;
    };

    double lastPercent = 0.0;

    // 主循环
    for (size_t imuindex = 1; imuindex < imudata.size()-1; ++imuindex)
    {
        lastimu = thisimu;
        laststate = navstate;
        thisimu = imudata[imuindex];
        imudt = thisimu.time - lastimu.time;

        // IMU误差补偿
        thisimu.dtheta = (thisimu.dtheta - thisimu.dt * navstate.gyrbias).cwiseQuotient(Vector3d::Ones() + navstate.gyrscale);
        thisimu.dvel = (thisimu.dvel - thisimu.dt * navstate.accbias).cwiseQuotient(Vector3d::Ones() + navstate.accscale);

        // GNSS索引调整
        while (gnssindex < gnssdata.size() && gnssdata[gnssindex].time < lastimu.time) ++gnssindex;
        if (gnssindex >= gnssdata.size()) break;

        // GNSS 更新逻辑
        if (fabs(lastimu.time - gnssdata[gnssindex].time) < 0.0001)
        {
            GNSSUpdate(navstate,gnssdata[gnssindex],kf, cfg.antlever, cfg.usegnssvel, lastimu, imudt);
            ErrorFeedback(kf, navstate);
            ++gnssindex;
            laststate = navstate;

            imudt = thisimu.time - lastimu.time;
            insMech(laststate, navstate, lastimu, thisimu);
            InsPropagate(navstate, thisimu, imudt, kf, cfg.corrtime);
        }
        else if (gnssdata[gnssindex].time >= lastimu.time && gnssdata[gnssindex].time <= thisimu.time)
        {
            IMU firstimu;
            IMU secondimu;
            interpolate(lastimu, thisimu, gnssdata[gnssindex].time, firstimu, secondimu);
            imudt = firstimu.time - lastimu.time;
            insMech(laststate, navstate, lastimu, firstimu);
            InsPropagate(navstate, firstimu, imudt, kf, cfg.corrtime);

            GNSSUpdate(navstate, gnssdata[gnssindex], kf, cfg.antlever, cfg.usegnssvel, firstimu, imudt);
            ErrorFeedback(kf, navstate);
            ++gnssindex;
            laststate = navstate;
            lastimu = firstimu;

            imudt = secondimu.time - lastimu.time;
            insMech(laststate, navstate, lastimu, secondimu);
            InsPropagate(navstate, secondimu, imudt, kf, cfg.corrtime);
        }
        else
        {
            insMech(laststate, navstate, lastimu, thisimu);
            InsPropagate(navstate, thisimu, imudt, kf, cfg.corrtime);
        }


        // 写入导航结果
        SaveNavResult(navfp, imuerrfp, stdfp, navstate, kf);

        // 进度显示
        double percent = static_cast<double>(imuindex) / imudata.size();
        if (percent - lastPercent > 0.01)
        {
            cout << "processing " << floor(percent * 100) << "%!" << endl;
            lastPercent = percent;
        }
    }

    // 关闭文件
    navfp.close();
    imuerrfp.close();
    stdfp.close();

    cout << "GNSS/INS Integration Processing Finished!" << endl;
    return 0;
}
