#include"struction.h"

//初始对准和纯惯导
void test01();
//Allan方差分析
void test02();
//组合导航解算
void test03();

int main()
{
	test01();
	test03();
	return 0;
}

//初始对准和纯惯导
void test01()
{
	string filename = "ReceivedTofile-COM4-2025_5_14_16-03-05.ASC";

	Vector3d euler;
	InitAlign(filename, euler);
	cout << std::fixed << std::setprecision(12);
	cout << "初始对准结果" << endl;
	cout << "roll:" << euler(0) << endl;
	cout << "pitch:" << euler(1) << endl;
	cout << "yaw:" << 0 << endl;

	cout << "Pureins is running!" << endl;
	pureimu(filename);
	cout << "Pureins is over!" << endl;
}

//Allan方差分析
void test02()
{
	string filename = "ReceivedTofile-COM4-2025_5_13_9-36-34.ASC";
	Allan(filename);
}

//组合导航解算
void test03()
{
	gnssins();
}