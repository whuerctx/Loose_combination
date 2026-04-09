#include"struction.h"

//求异常重力
double gravity(const Vector3d& blh)
{
    double sinphi = sin(blh[0]);
    double sin2 = sinphi * sinphi;
    double sin4 = sin2 * sin2;

    // normal gravity at equator, 赤道处正常重力
    double gamma_a = 9.7803267715;
    // series expansion of normal gravity at given latitude, 给定纬度处正常重力的级数展开
    double gamma_0 = gamma_a * (1 + 0.0052790414 * sin2 + 0.0000232718 * sin4 + 0.0000001262 * sin2 * sin4 +
        0.0000000007 * sin4 * sin4);
    // changes of normal gravity with height, 正常重力随高度变化
    double gamma = gamma_0 - (3.0877e-6 - 4.3e-9 * sin2) * blh[2] + 0.72e-12 * blh[2] * blh[2];

    return gamma;
}

//曲率
Vector2d meridianPrimeVerticalRadius(double lat)
{
    double tmp, sqrttmp;

    tmp = sin(lat);
    tmp *= tmp;
    tmp = 1 - WGS84_E1 * tmp;
    sqrttmp = sqrt(tmp);

    return { WGS84_RA * (1 - WGS84_E1) / (sqrttmp * tmp), WGS84_RA / sqrttmp };
}

//计算rn
double RN(double lat)
{
    double sinlat = sin(lat);
    return WGS84_RA / sqrt(1.0 - WGS84_E1 * sinlat * sinlat);
}

//计算rm
double RM(double lat)
{
    double sinlat = sin(lat);
    return WGS84_RA * (1 - WGS84_E1) / pow(1 - WGS84_E1 * sinlat * sinlat, 1.5);
}

//计算qne
Quaterniond getqne(const Vector3d& blh)
{
    Quaterniond quat;

    double coslon, sinlon, coslat, sinlat;

    coslon = cos(blh[1] * 0.5);
    sinlon = sin(blh[1] * 0.5);
    coslat = cos(-M_PI * 0.25 - blh[0] * 0.5);
    sinlat = sin(-M_PI * 0.25 - blh[0] * 0.5);

    quat.w() = coslat * coslon;
    quat.x() = -sinlat * sinlon;
    quat.y() = sinlat * coslon;
    quat.z() = coslat * sinlon;

    return quat.normalized();
}

//四元数转blh
Vector3d blh(const Quaterniond& qne, double height)
{
    return { -2 * atan(qne.y() / qne.w()) - M_PI * 0.5, 2 * atan2(qne.z(), qne.w()), height };
}

//旋转矩阵
Matrix3d DRi(const Vector3d& blh)
{
    Matrix3d dri = Matrix3d::Zero();

    Eigen::Vector2d rmn = meridianPrimeVerticalRadius(blh[0]);

    dri(0, 0) = 1.0 / (rmn[0] + blh[2]);
    dri(1, 1) = 1.0 / ((rmn[1] + blh[2]) * cos(blh[0]));
    dri(2, 2) = -1;
    return dri;
}

//坐标转换
void XYZ2BLH(const Vector3d& xyz, Vector3d& blh)
{
    double X = xyz(0);
    double Y = xyz(1);
    double Z = xyz(2);

    double lon = atan2(Y, X);

    double p = sqrt(X * X + Y * Y);
    double phi = atan2(Z, p * (1 - WGS84_E1));  // 初始纬度估计（弧度）
    double phi_prev = 0.0;
    double N = 0.0;
    double h = 0.0;
    const double tol = 1e-14;
    int max_iter = 100;
    int iter = 0;

    while (fabs(phi - phi_prev) > tol && iter < max_iter)
    {
        phi_prev = phi;
        N = WGS84_RA / sqrt(1 - WGS84_E1 * sin(phi) * sin(phi));
        h = p / cos(phi) - N;
        phi = atan2(Z, p * (1 - WGS84_E1 * (N / (N + h))));
        iter++;
    }

    blh(0) = phi * R2D;
    blh(1) = lon * R2D;
    blh(2) = h;
}