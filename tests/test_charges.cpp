#include <iostream>
#include "EnergyScorer.hpp"

int main() {
    bool ok = NucEnergy::VerifyStandardResidueCharges(&std::cerr);
    std::cout << "Charge conservation check: " << (ok ? "PASS" : "FAIL") << std::endl;
    return ok ? 0 : 1;
}
