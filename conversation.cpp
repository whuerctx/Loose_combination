#include"struction.h"

//欧拉角转方向余弦矩
Matrix3d euler2matrix(const Vector3d& euler)
{
    return Matrix3d(Eigen::AngleAxisd(euler[2], Vector3d::UnitZ()) *
        Eigen::AngleAxisd(euler[1], Vector3d::UnitY()) *
        Eigen::AngleAxisd(euler[0], Vector3d::UnitX()));
}


//欧拉角转四元数
Quaterniond euler2quaternion(const Vector3d& euler)
{
    return Quaterniond(Eigen::AngleAxisd(euler[2], Vector3d::UnitZ()) *
        Eigen::AngleAxisd(euler[1], Vector3d::UnitY()) *
        Eigen::AngleAxisd(euler[0], Vector3d::UnitX()));
}

//四元数转方向余弦矩阵
Matrix3d quaternion2matrix(const Quaterniond& quaternion)
{
    return quaternion.toRotationMatrix();
}

//四元数转欧拉角
Vector3d quaternion2euler(const Quaterniond& quaternion)
{
    return matrix2euler(quaternion.toRotationMatrix());
}

//反对称矩阵
Matrix3d skewSymmetric(const Vector3d& vector)
{
    Matrix3d mat;
    mat << 0, -vector(2), vector(1), vector(2), 0, -vector(0), -vector(1), vector(0), 0;
    return mat;
}

//方向余弦矩阵转欧拉角
Vector3d matrix2euler(const Eigen::Matrix3d& dcm)
{
    Vector3d euler;

    euler[1] = atan(-dcm(2, 0) / sqrt(dcm(2, 1) * dcm(2, 1) + dcm(2, 2) * dcm(2, 2)));

    if (dcm(2, 0) <= -0.999) {
        euler[0] = 0;
        euler[2] = atan2((dcm(1, 2) - dcm(0, 1)), (dcm(0, 2) + dcm(1, 1)));
        std::cout << "[WARNING] Rotation::matrix2euler: Singular Euler Angle! Set the roll angle to 0!" << std::endl;
    }
    else if (dcm(2, 0) >= 0.999) {
        euler[0] = 0;
        euler[2] = M_PI + atan2((dcm(1, 2) + dcm(0, 1)), (dcm(0, 2) - dcm(1, 1)));
        std::cout << "[WARNING] Rotation::matrix2euler: Singular Euler Angle! Set the roll angle to 0!" << std::endl;
    }
    else {
        euler[0] = atan2(dcm(2, 1), dcm(2, 2));
        euler[2] = atan2(dcm(1, 0), dcm(0, 0));
    }


    if (euler[2] < 0) {
        euler[2] = M_PI * 2 + euler[2];
    }

    return euler;
}


//旋转矢量转四元数
Quaterniond rotvec2quaternion(const Vector3d& rotvec)
{
    double angle = rotvec.norm();
    Vector3d vec = rotvec.normalized();
    return Quaterniond(Eigen::AngleAxisd(angle, vec));
}

//四元数转旋转矢量
Vector3d quaternion2vector(const Quaterniond& quaternion)
{
    Eigen::AngleAxisd axisd(quaternion);
    return axisd.angle() * axisd.axis();
}