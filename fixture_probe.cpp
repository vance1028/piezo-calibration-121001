#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "请指定检修读数文件。\n";
        return 2;
    }
    std::ifstream data(argv[1]);
    std::string line;
    if (!std::getline(data, line) ||
        line != "exc_volt,footprint,mean_um,tilt_um_per_mm,charge_nc_per_mm") {
        std::cerr << "检修读数表头无效。\n";
        return 2;
    }
    int count = 0;
    while (std::getline(data, line)) {
        std::istringstream row(line);
        std::string voltage, footprint, mean, tilt, charge;
        if (!std::getline(row, voltage, ',') || !std::getline(row, footprint, ',') ||
            !std::getline(row, mean, ',') || !std::getline(row, tilt, ',') ||
            !std::getline(row, charge)) {
            std::cerr << "检修读数缺少列。\n";
            return 2;
        }
        if (std::stod(voltage) == 2.0) {
            std::cout << footprint << " displacement_um=" << std::stod(mean)
                << " tilt_um_per_mm=" << std::stod(tilt)
                << " charge_nc_per_mm=" << std::stod(charge) << '\n';
            ++count;
        }
    }
    return count == 2 ? 0 : 2;
}
