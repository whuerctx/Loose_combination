#include"struction.h"

int pureimu(const string filename)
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

    ofstream fout("pureins.txt");
    if (!fout.is_open())
    {
        cerr << "无法打开文件" << std::endl;
        return -1;
    }


    PVA pvapre, pvacur;
    IMU imupre, imucur;
    //设置初始的PVA
    pvapre.att.euler = Vector3d(roll0 * D2R, pitch0 * D2R, yaw0 * D2R);
    pvapre.att.cbn = euler2matrix(pvapre.att.euler);
    pvapre.att.qbn = euler2quaternion(pvapre.att.euler);
    pvapre.vel = Vector3d(0.000, -0.000, 0.000);
    pvapre.pos = Vector3d(latitude0 * D2R, longitude0 * D2R, height0);

    for (int i = 1; i < data.size() - STATIC_SAMPLE_COUNT; ++i) {
        imucur = data[i + STATIC_SAMPLE_COUNT];
        imupre = data[i + STATIC_SAMPLE_COUNT - 1];
        imucur.dt = imucur.time - imupre.time;

        fout << std::fixed << std::setprecision(6);
        fout << 0 << " ";
        fout << imupre.time << " ";
        fout << pvapre.pos(0) * R2D << " " << pvapre.pos(1) * R2D << " " << pvapre.pos(2) << " ";
        fout << pvapre.vel(0) << " " << pvapre.vel(1) << " " << pvapre.vel(2) << " ";
        fout << pvapre.att.euler(0) * R2D << " "
            << pvapre.att.euler(1) * R2D << " "
            << pvapre.att.euler(2) * R2D << "\n";
        insMech(pvapre, pvacur, imupre, imucur);
        pvapre = pvacur;
    }
    fout.close();
    return 0;
}