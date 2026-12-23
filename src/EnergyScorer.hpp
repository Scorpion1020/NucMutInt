#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "Structure.hpp"

namespace NucEnergy {

constexpr double kCoulombConst = 332.0636;      // kcal*A / (mol*e^2)
constexpr double kPi = 3.14159265358979323846;
constexpr double kSolvPrefactor = 2.0 / (4.0 * 5.5683279968317077); // 2 / (4 * pi^(3/2))
constexpr double kDefaultCutoff = 10.0;         // A
constexpr double kHbondCutoff = 3.6;            // A
constexpr double kSolvCutoff = 6.0;             // A
constexpr double kLjSoftFraction = 0.75;        // C1 linear ramp below 0.75 * Rmin
constexpr double kLjPairCap = 10.0;             // kcal/mol per atom pair
constexpr double kElecMinR = 1.5;               // A
constexpr double kHbondMinR = 2.2;              // A
constexpr double kHbondR0 = 2.90;               // A
constexpr double kSolvMinR = 2.0;               // A

enum class HBondRole : uint8_t {
    None = 0,
    Donor = 1,
    Acceptor = 2,
    Both = 3
};

inline bool CanFormHBond(HBondRole a, HBondRole b) {
    const uint8_t ia = static_cast<uint8_t>(a);
    const uint8_t ib = static_cast<uint8_t>(b);
    return ((ia & 1) && (ib & 2)) || ((ia & 2) && (ib & 1));
}

struct AtomFFParam {
    double rStar = 1.9080;       // Half-minimum distance R* (A), Rmin_ij = rStar_i + rStar_j
    double epsilon = 0.0860;     // Well depth (kcal/mol)
    double charge = 0.0;         // United-atom partial charge (e)
    double dgFree = 0.0;         // EEF1 reference solvation free energy (kcal/mol)
    double volume = 14.7;        // EEF1 atomic volume (A^3)
    double lambda = 3.5;         // EEF1 correlation length (A)
    HBondRole hbondRole = HBondRole::None;
    bool chargedPolar = false;
    bool isFallback = false;
};

struct EnergyBreakdown {
    double vdw = 0.0;
    double elec = 0.0;
    double hbond = 0.0;
    double solv = 0.0;

    double total() const { return vdw + elec + hbond + solv; }

    EnergyBreakdown& operator+=(const EnergyBreakdown& rhs) {
        vdw += rhs.vdw;
        elec += rhs.elec;
        hbond += rhs.hbond;
        solv += rhs.solv;
        return *this;
    }

    EnergyBreakdown operator-(const EnergyBreakdown& rhs) const {
        return {vdw - rhs.vdw, elec - rhs.elec, hbond - rhs.hbond, solv - rhs.solv};
    }
};

struct ResidueDelta {
    std::string label;
    EnergyBreakdown orig;
    EnergyBreakdown mut;
    EnergyBreakdown delta;
    double localNucVdwDelta = 0.0; // Filled only for mutated nucleic acid sites
    bool hasFallback = false;
};

struct EnergyConfig {
    double cutoff = kDefaultCutoff;
    std::string customParamsPath;
};

struct EnergyReport {
    EnergyBreakdown origTotal;
    EnergyBreakdown mutTotal;
    EnergyBreakdown deltaTotal;
    std::vector<ResidueDelta> mutatedSiteDeltas;
    std::vector<ResidueDelta> topProteinResidues;
    std::vector<std::string> origUnparameterized;
    std::vector<std::string> mutUnparameterized;
    size_t totalResiduePairs = 0;
    size_t evaluatedResiduePairs = 0;
    double elapsedMs = 0.0;
    double cutoff = kDefaultCutoff;
    std::string customParamsPath;
    size_t customAtomsLoaded = 0;
};

namespace detail {

// EEF1 heavy-atom parameter archetypes (Lazaridis & Karplus, Proteins 1999) + AMBER ff14SB/OL15 LJ.
inline AtomFFParam MakeAliphaticC(double charge = 0.0) {
    return {1.9080, 0.1094, charge, 1.50, 21.3, 3.5, HBondRole::None, false, false};
}
inline AtomFFParam MakeAromaticC(double charge = 0.0) {
    return {1.9080, 0.0860, charge, -0.05, 18.0, 3.5, HBondRole::None, false, false};
}
inline AtomFFParam MakeCarbonylC(double charge = 0.0) {
    return {1.9080, 0.0860, charge, 0.00, 14.7, 3.5, HBondRole::None, false, false};
}
inline AtomFFParam MakePolarN(double charge, HBondRole role, bool charged = false) {
    const double dg = charged ? -10.00 : -4.00;
    const double lam = charged ? 6.0 : 3.5;
    return {1.8240, 0.1700, charge, dg, 11.2, lam, role, charged, false};
}
inline AtomFFParam MakeCarbonylO(double charge, HBondRole role = HBondRole::Acceptor) {
    return {1.6612, 0.2100, charge, -3.50, 10.8, 3.5, role, false, false};
}
inline AtomFFParam MakeHydroxylO(double charge, HBondRole role = HBondRole::Both) {
    return {1.7210, 0.2104, charge, -4.50, 10.8, 3.5, role, false, false};
}
inline AtomFFParam MakeEtherO(double charge, HBondRole role = HBondRole::Acceptor) {
    return {1.6837, 0.1700, charge, -2.50, 10.8, 3.5, role, false, false};
}
inline AtomFFParam MakeChargedO(double charge, HBondRole role = HBondRole::Acceptor) {
    return {1.6612, 0.2100, charge, -10.00, 10.8, 6.0, role, true, false};
}
inline AtomFFParam MakePhosphateP(double charge) {
    return {2.1000, 0.2000, charge, -1.00, 14.7, 3.5, HBondRole::None, false, false};
}
inline AtomFFParam MakeSulfur(double charge, HBondRole role = HBondRole::None) {
    return {2.0000, 0.2500, charge, -0.50, 14.7, 3.5, role, false, false};
}

using FFTable = std::unordered_map<std::string, std::unordered_map<std::string, AtomFFParam>>;

inline void AddBackbone(FFTable& db, const std::string& res) {
    db[res]["N"]  = MakePolarN(-0.140, HBondRole::Donor, false);
    db[res]["CA"] = MakeAliphaticC(0.110);
    db[res]["C"]  = MakeCarbonylC(0.597);
    db[res]["O"]  = MakeCarbonylO(-0.567, HBondRole::Acceptor);
    db[res]["OXT"] = MakeChargedO(0.0, HBondRole::Acceptor);
}

inline void AddNucBackbone(FFTable& db, const std::string& res, bool isRNA) {
    // Phosphate unit sum: 1.166 - 0.776 - 0.776 - 0.307 - 0.307 = -1.000 e
    db[res]["P"]   = MakePhosphateP(1.166);
    db[res]["OP1"] = MakeChargedO(-0.776, HBondRole::Acceptor);
    db[res]["OP2"] = MakeChargedO(-0.776, HBondRole::Acceptor);
    db[res]["O1P"] = db[res]["OP1"]; // Legacy PDB alias
    db[res]["O2P"] = db[res]["OP2"]; // Legacy PDB alias
    db[res]["O5'"] = MakeEtherO(-0.307, HBondRole::Acceptor);
    db[res]["O3'"] = MakeEtherO(-0.307, HBondRole::Acceptor);
    // Sugar unit sum: 0.000 e
    db[res]["C5'"] = MakeAliphaticC(0.000);
    db[res]["C4'"] = MakeAliphaticC(0.180);
    db[res]["O4'"] = MakeEtherO(-0.360, HBondRole::Acceptor);
    db[res]["C3'"] = MakeAliphaticC(0.000);
    db[res]["C1'"] = MakeAliphaticC(0.180);
    if (isRNA) {
        db[res]["C2'"] = MakeAliphaticC(0.240);
        db[res]["O2'"] = MakeHydroxylO(-0.240, HBondRole::Both);
    } else {
        db[res]["C2'"] = MakeAliphaticC(0.000);
    }
}

inline void AddAdenine(FFTable& db, const std::string& res) {
    // Sum: -0.05 + 0.15 - 0.50 + 0.05 + 0.65 - 0.10 - 0.65 + 0.45 - 0.55 + 0.55 = 0.000 e
    db[res]["N9"] = MakePolarN(-0.050, HBondRole::None, false);
    db[res]["C8"] = MakeAromaticC(0.150);
    db[res]["N7"] = MakePolarN(-0.500, HBondRole::Acceptor, false);
    db[res]["C5"] = MakeAromaticC(0.050);
    db[res]["C6"] = MakeAromaticC(0.650);
    db[res]["N6"] = MakePolarN(-0.100, HBondRole::Donor, false);
    db[res]["N1"] = MakePolarN(-0.650, HBondRole::Acceptor, false);
    db[res]["C2"] = MakeAromaticC(0.450);
    db[res]["N3"] = MakePolarN(-0.550, HBondRole::Acceptor, false);
    db[res]["C4"] = MakeAromaticC(0.550);
}

inline void AddGuanine(FFTable& db, const std::string& res) {
    // Sum: 0.05 + 0.15 - 0.50 + 0.05 + 0.55 - 0.55 - 0.10 + 0.75 - 0.10 - 0.60 + 0.30 = 0.000 e
    db[res]["N9"] = MakePolarN(0.050, HBondRole::None, false);
    db[res]["C8"] = MakeAromaticC(0.150);
    db[res]["N7"] = MakePolarN(-0.500, HBondRole::Acceptor, false);
    db[res]["C5"] = MakeAromaticC(0.050);
    db[res]["C6"] = MakeCarbonylC(0.550);
    db[res]["O6"] = MakeCarbonylO(-0.550, HBondRole::Acceptor);
    db[res]["N1"] = MakePolarN(-0.100, HBondRole::Donor, false);
    db[res]["C2"] = MakeCarbonylC(0.750);
    db[res]["N2"] = MakePolarN(-0.100, HBondRole::Donor, false);
    db[res]["N3"] = MakePolarN(-0.600, HBondRole::Acceptor, false);
    db[res]["C4"] = MakeAromaticC(0.300);
}

inline void AddCytosine(FFTable& db, const std::string& res) {
    // Sum: -0.05 + 0.75 - 0.60 - 0.65 + 0.75 - 0.10 - 0.15 + 0.05 = 0.000 e
    db[res]["N1"] = MakePolarN(-0.050, HBondRole::None, false);
    db[res]["C2"] = MakeCarbonylC(0.750);
    db[res]["O2"] = MakeCarbonylO(-0.600, HBondRole::Acceptor);
    db[res]["N3"] = MakePolarN(-0.650, HBondRole::Acceptor, false);
    db[res]["C4"] = MakeAromaticC(0.750);
    db[res]["N4"] = MakePolarN(-0.100, HBondRole::Donor, false);
    db[res]["C5"] = MakeAromaticC(-0.150);
    db[res]["C6"] = MakeAromaticC(0.050);
}

inline void AddThymine(FFTable& db, const std::string& res) {
    // Sum: -0.05 + 0.55 - 0.55 - 0.10 + 0.55 - 0.55 + 0.05 + 0.00 + 0.10 = 0.000 e
    db[res]["N1"]  = MakePolarN(-0.050, HBondRole::None, false);
    db[res]["C2"]  = MakeCarbonylC(0.550);
    db[res]["O2"]  = MakeCarbonylO(-0.550, HBondRole::Acceptor);
    db[res]["N3"]  = MakePolarN(-0.100, HBondRole::Donor, false);
    db[res]["C4"]  = MakeCarbonylC(0.550);
    db[res]["O4"]  = MakeCarbonylO(-0.550, HBondRole::Acceptor);
    db[res]["C5"]  = MakeAromaticC(0.050);
    db[res]["C7"]  = MakeAliphaticC(0.000);
    db[res]["C5M"] = db[res]["C7"]; // Legacy PDB alias
    db[res]["C6"]  = MakeAromaticC(0.100);
}

inline void AddUracil(FFTable& db, const std::string& res) {
    // Sum: -0.05 + 0.55 - 0.55 - 0.10 + 0.55 - 0.55 + 0.05 + 0.10 = 0.000 e
    db[res]["N1"] = MakePolarN(-0.050, HBondRole::None, false);
    db[res]["C2"] = MakeCarbonylC(0.550);
    db[res]["O2"] = MakeCarbonylO(-0.550, HBondRole::Acceptor);
    db[res]["N3"] = MakePolarN(-0.100, HBondRole::Donor, false);
    db[res]["C4"] = MakeCarbonylC(0.550);
    db[res]["O4"] = MakeCarbonylO(-0.550, HBondRole::Acceptor);
    db[res]["C5"] = MakeAromaticC(0.050);
    db[res]["C6"] = MakeAromaticC(0.100);
}

inline FFTable BuildDefaultFFTable() {
    FFTable db;

    // 20 Standard Amino Acids (+ protonation/history aliases)
    AddBackbone(db, "GLY");

    AddBackbone(db, "ALA");
    db["ALA"]["CB"] = MakeAliphaticC(0.0);

    AddBackbone(db, "VAL");
    db["VAL"]["CB"]  = MakeAliphaticC(0.0);
    db["VAL"]["CG1"] = MakeAliphaticC(0.0);
    db["VAL"]["CG2"] = MakeAliphaticC(0.0);

    AddBackbone(db, "LEU");
    db["LEU"]["CB"]  = MakeAliphaticC(0.0);
    db["LEU"]["CG"]  = MakeAliphaticC(0.0);
    db["LEU"]["CD1"] = MakeAliphaticC(0.0);
    db["LEU"]["CD2"] = MakeAliphaticC(0.0);

    AddBackbone(db, "ILE");
    db["ILE"]["CB"]  = MakeAliphaticC(0.0);
    db["ILE"]["CG1"] = MakeAliphaticC(0.0);
    db["ILE"]["CG2"] = MakeAliphaticC(0.0);
    db["ILE"]["CD1"] = MakeAliphaticC(0.0);

    AddBackbone(db, "PRO");
    db["PRO"]["N"]  = MakePolarN(-0.255, HBondRole::None, false);
    db["PRO"]["CA"] = MakeAliphaticC(0.075);
    db["PRO"]["CB"] = MakeAliphaticC(0.0);
    db["PRO"]["CG"] = MakeAliphaticC(0.0);
    db["PRO"]["CD"] = MakeAliphaticC(0.150);

    AddBackbone(db, "PHE");
    db["PHE"]["CB"]  = MakeAliphaticC(0.0);
    db["PHE"]["CG"]  = MakeAromaticC(0.0);
    db["PHE"]["CD1"] = MakeAromaticC(0.0);
    db["PHE"]["CD2"] = MakeAromaticC(0.0);
    db["PHE"]["CE1"] = MakeAromaticC(0.0);
    db["PHE"]["CE2"] = MakeAromaticC(0.0);
    db["PHE"]["CZ"]  = MakeAromaticC(0.0);

    AddBackbone(db, "TYR");
    db["TYR"]["CB"]  = MakeAliphaticC(0.0);
    db["TYR"]["CG"]  = MakeAromaticC(0.0);
    db["TYR"]["CD1"] = MakeAromaticC(0.0);
    db["TYR"]["CD2"] = MakeAromaticC(0.0);
    db["TYR"]["CE1"] = MakeAromaticC(0.0);
    db["TYR"]["CE2"] = MakeAromaticC(0.0);
    db["TYR"]["CZ"]  = MakeAromaticC(0.240);
    db["TYR"]["OH"]  = MakeHydroxylO(-0.240, HBondRole::Both);

    AddBackbone(db, "TRP");
    db["TRP"]["CB"]  = MakeAliphaticC(0.0);
    db["TRP"]["CG"]  = MakeAromaticC(0.0);
    db["TRP"]["CD1"] = MakeAromaticC(0.070);
    db["TRP"]["CD2"] = MakeAromaticC(0.0);
    db["TRP"]["NE1"] = MakePolarN(-0.140, HBondRole::Donor, false);
    db["TRP"]["CE2"] = MakeAromaticC(0.070);
    db["TRP"]["CE3"] = MakeAromaticC(0.0);
    db["TRP"]["CZ2"] = MakeAromaticC(0.0);
    db["TRP"]["CZ3"] = MakeAromaticC(0.0);
    db["TRP"]["CH2"] = MakeAromaticC(0.0);

    AddBackbone(db, "SER");
    db["SER"]["CB"] = MakeAliphaticC(0.240);
    db["SER"]["OG"] = MakeHydroxylO(-0.240, HBondRole::Both);

    AddBackbone(db, "THR");
    db["THR"]["CB"]  = MakeAliphaticC(0.240);
    db["THR"]["OG1"] = MakeHydroxylO(-0.240, HBondRole::Both);
    db["THR"]["CG2"] = MakeAliphaticC(0.0);

    AddBackbone(db, "CYS");
    db["CYS"]["CB"] = MakeAliphaticC(0.140);
    db["CYS"]["SG"] = MakeSulfur(-0.140, HBondRole::Donor);

    AddBackbone(db, "CYX");
    db["CYX"]["CB"] = MakeAliphaticC(0.050);
    db["CYX"]["SG"] = MakeSulfur(-0.050, HBondRole::None);

    AddBackbone(db, "MET");
    db["MET"]["CB"] = MakeAliphaticC(0.0);
    db["MET"]["CG"] = MakeAliphaticC(0.100);
    db["MET"]["SD"] = MakeSulfur(-0.200, HBondRole::None);
    db["MET"]["CE"] = MakeAliphaticC(0.100);

    AddBackbone(db, "MSE");
    db["MSE"]["CB"] = MakeAliphaticC(0.0);
    db["MSE"]["CG"] = MakeAliphaticC(0.100);
    db["MSE"]["SE"] = {1.9000, 0.2900, -0.200, -0.50, 16.0, 3.5, HBondRole::None, false, false};
    db["MSE"]["CE"] = MakeAliphaticC(0.100);

    AddBackbone(db, "ASN");
    db["ASN"]["CB"]  = MakeAliphaticC(0.0);
    db["ASN"]["CG"]  = MakeCarbonylC(0.690);
    db["ASN"]["OD1"] = MakeCarbonylO(-0.590, HBondRole::Acceptor);
    db["ASN"]["ND2"] = MakePolarN(-0.100, HBondRole::Donor, false);

    AddBackbone(db, "GLN");
    db["GLN"]["CB"]  = MakeAliphaticC(0.0);
    db["GLN"]["CG"]  = MakeAliphaticC(0.0);
    db["GLN"]["CD"]  = MakeCarbonylC(0.690);
    db["GLN"]["OE1"] = MakeCarbonylO(-0.590, HBondRole::Acceptor);
    db["GLN"]["NE2"] = MakePolarN(-0.100, HBondRole::Donor, false);

    AddBackbone(db, "ASP");
    db["ASP"]["CB"]  = MakeAliphaticC(0.0);
    db["ASP"]["CG"]  = MakeCarbonylC(0.600);
    db["ASP"]["OD1"] = MakeChargedO(-0.800, HBondRole::Acceptor);
    db["ASP"]["OD2"] = MakeChargedO(-0.800, HBondRole::Acceptor);

    AddBackbone(db, "GLU");
    db["GLU"]["CB"]  = MakeAliphaticC(0.0);
    db["GLU"]["CG"]  = MakeAliphaticC(0.0);
    db["GLU"]["CD"]  = MakeCarbonylC(0.600);
    db["GLU"]["OE1"] = MakeChargedO(-0.800, HBondRole::Acceptor);
    db["GLU"]["OE2"] = MakeChargedO(-0.800, HBondRole::Acceptor);

    AddBackbone(db, "LYS");
    db["LYS"]["CB"] = MakeAliphaticC(0.0);
    db["LYS"]["CG"] = MakeAliphaticC(0.0);
    db["LYS"]["CD"] = MakeAliphaticC(0.0);
    db["LYS"]["CE"] = MakeAliphaticC(0.300);
    db["LYS"]["NZ"] = MakePolarN(0.700, HBondRole::Donor, true);

    AddBackbone(db, "ARG");
    db["ARG"]["CB"]  = MakeAliphaticC(0.0);
    db["ARG"]["CG"]  = MakeAliphaticC(0.0);
    db["ARG"]["CD"]  = MakeAliphaticC(0.200);
    db["ARG"]["NE"]  = MakePolarN(-0.100, HBondRole::Donor, true);
    db["ARG"]["CZ"]  = MakeCarbonylC(0.600);
    db["ARG"]["NH1"] = MakePolarN(0.150, HBondRole::Donor, true);
    db["ARG"]["NH2"] = MakePolarN(0.150, HBondRole::Donor, true);

    // Default neutral HIS follows HIE tautomer (ND1 acceptor, NE2 donor).
    for (const char* h : {"HIS", "HIE", "HSE"}) {
        AddBackbone(db, h);
        db[h]["CB"]  = MakeAliphaticC(0.0);
        db[h]["CG"]  = MakeAromaticC(0.0);
        db[h]["ND1"] = MakePolarN(-0.380, HBondRole::Acceptor, false);
        db[h]["CE1"] = MakeAromaticC(0.340);
        db[h]["NE2"] = MakePolarN(-0.080, HBondRole::Donor, false);
        db[h]["CD2"] = MakeAromaticC(0.120);
    }
    for (const char* h : {"HID", "HSD"}) {
        AddBackbone(db, h);
        db[h]["CB"]  = MakeAliphaticC(0.0);
        db[h]["CG"]  = MakeAromaticC(0.0);
        db[h]["ND1"] = MakePolarN(-0.080, HBondRole::Donor, false);
        db[h]["CE1"] = MakeAromaticC(0.340);
        db[h]["NE2"] = MakePolarN(-0.380, HBondRole::Acceptor, false);
        db[h]["CD2"] = MakeAromaticC(0.120);
    }
    for (const char* h : {"HIP", "HSP"}) {
        AddBackbone(db, h);
        db[h]["CB"]  = MakeAliphaticC(0.0);
        db[h]["CG"]  = MakeAromaticC(0.0);
        db[h]["ND1"] = MakePolarN(0.200, HBondRole::Donor, true);
        db[h]["CE1"] = MakeAromaticC(0.400);
        db[h]["NE2"] = MakePolarN(0.200, HBondRole::Donor, true);
        db[h]["CD2"] = MakeAromaticC(0.200);
    }

    // Standard DNA nucleotides
    AddNucBackbone(db, "DA", false); AddAdenine(db, "DA");
    AddNucBackbone(db, "DG", false); AddGuanine(db, "DG");
    AddNucBackbone(db, "DC", false); AddCytosine(db, "DC");
    AddNucBackbone(db, "DT", false); AddThymine(db, "DT");

    // Standard RNA nucleotides
    AddNucBackbone(db, "A", true); AddAdenine(db, "A");
    AddNucBackbone(db, "G", true); AddGuanine(db, "G");
    AddNucBackbone(db, "C", true); AddCytosine(db, "C");
    AddNucBackbone(db, "U", true); AddUracil(db, "U");

    return db;
}

inline AtomFFParam MakeFallbackParam(const Atom& atom) {
    // Explicit safe fallback for unparameterized HETATM residues:
    // keep element-level LJ and neutral EEF1 solvation, but force charge=0 and hbond=None
    // so we never fabricate misleading electrostatic or H-bond energies.
    const std::string e = NormalizeElement(atom.element);
    AtomFFParam p;
    p.charge = 0.0;
    p.hbondRole = HBondRole::None;
    p.chargedPolar = false;
    p.isFallback = true;
    p.lambda = 3.5;

    if (e == "C") {
        p.rStar = 1.9080; p.epsilon = 0.0860; p.dgFree = 0.50; p.volume = 18.0;
    } else if (e == "N") {
        p.rStar = 1.8240; p.epsilon = 0.1700; p.dgFree = -2.00; p.volume = 11.2;
    } else if (e == "O") {
        p.rStar = 1.6612; p.epsilon = 0.2100; p.dgFree = -2.00; p.volume = 10.8;
    } else if (e == "P") {
        p.rStar = 2.1000; p.epsilon = 0.2000; p.dgFree = -1.00; p.volume = 14.7;
    } else if (e == "S") {
        p.rStar = 2.0000; p.epsilon = 0.2500; p.dgFree = -0.50; p.volume = 14.7;
    } else if (e == "F") {
        p.rStar = 1.7500; p.epsilon = 0.0610; p.dgFree = 0.50; p.volume = 11.0;
    } else if (e == "CL") {
        p.rStar = 1.9480; p.epsilon = 0.2650; p.dgFree = 0.00; p.volume = 22.0;
    } else if (e == "BR") {
        p.rStar = 2.0200; p.epsilon = 0.3200; p.dgFree = 0.00; p.volume = 26.0;
    } else {
        p.rStar = GetVdwRadius(atom) * 1.122462;
        p.epsilon = 0.0860; p.dgFree = 0.0; p.volume = 14.7;
    }
    return p;
}

inline HBondRole ParseHBondRole(const std::string& token) {
    const std::string t = ToUpperAscii(trim(token));
    if (t == "D" || t == "DONOR") return HBondRole::Donor;
    if (t == "A" || t == "ACCEPTOR") return HBondRole::Acceptor;
    if (t == "B" || t == "BOTH") return HBondRole::Both;
    return HBondRole::None;
}

inline size_t LoadCustomParamsFile(const std::string& path, FFTable& db) {
    if (path.empty()) {
        return 0;
    }
    std::ifstream in(path);
    if (!in) {
        std::cerr << "[Energy] Warning: failed to open custom params file: " << path << std::endl;
        return 0;
    }

    size_t loaded = 0;
    std::string line;
    int lineNo = 0;
    while (std::getline(in, line)) {
        ++lineNo;
        std::string trimmed = trim(line);
        if (trimmed.empty() || trimmed[0] == '#') {
            continue;
        }
        std::istringstream iss(trimmed);
        std::string tag, resName, atomName, roleTok;
        double rStar = 0.0, epsilon = 0.0, charge = 0.0;
        int chargedFlag = 0;
        double dgFree = 0.0, volume = 14.7, lambda = 3.5;

        if (!(iss >> tag >> resName >> atomName >> rStar >> epsilon >> charge
                  >> roleTok >> chargedFlag >> dgFree >> volume >> lambda) ||
            ToUpperAscii(tag) != "ATOM") {
            std::cerr << "[Energy] Warning: ignoring malformed line " << lineNo
                      << " in " << path << std::endl;
            continue;
        }
        AtomFFParam p;
        p.rStar = rStar;
        p.epsilon = epsilon;
        p.charge = charge;
        p.hbondRole = ParseHBondRole(roleTok);
        p.chargedPolar = (chargedFlag != 0);
        p.dgFree = dgFree;
        p.volume = volume;
        p.lambda = (lambda > 1e-6) ? lambda : 3.5;
        p.isFallback = false;

        db[ToUpperAscii(resName)][ToUpperAscii(atomName)] = p;
        ++loaded;
    }
    return loaded;
}

inline const AtomFFParam& LookupParam(const FFTable& db, const Atom& atom, bool& usedFallback) {
    thread_local AtomFFParam fallbackBuf;
    const std::string resKey = ToUpperAscii(trim(atom.resName));
    const std::string atomKey = ToUpperAscii(trim(atom.atomName));

    auto rIt = db.find(resKey);
    if (rIt != db.end()) {
        auto aIt = rIt->second.find(atomKey);
        if (aIt != rIt->second.end()) {
            usedFallback = false;
            return aIt->second;
        }
    }
    usedFallback = true;
    fallbackBuf = MakeFallbackParam(atom);
    return fallbackBuf;
}

inline double PairLJShifted(double r, double rMin, double eps, double cutoff) {
    if (r >= cutoff || eps <= 0.0 || rMin <= 0.0) {
        return 0.0;
    }
    auto rawLJ = [&](double d) -> double {
        double ratio = rMin / d;
        double r6 = ratio * ratio * ratio;
        r6 = r6 * r6;
        return eps * (r6 * r6 - 2.0 * r6);
    };

    const double shift = rawLJ(cutoff);
    const double rSwitch = kLjSoftFraction * rMin;
    if (r >= rSwitch) {
        return rawLJ(r) - shift;
    }

    // C1 linear soft repulsion below rSwitch, capped to avoid numerical blow-up on rigid clashes.
    const double invS = rMin / rSwitch;
    const double invS6 = invS * invS * invS * invS * invS * invS;
    const double eSwitch = eps * (invS6 * invS6 - 2.0 * invS6) - shift;
    const double dEdR = (-12.0 * eps / rSwitch) * (invS6 * invS6 - invS6);
    const double eLin = eSwitch + dEdR * (r - rSwitch);
    return std::min(eLin, kLjPairCap);
}

inline double PairElecShifted(double r, double q1, double q2, double cutoff) {
    if (r >= cutoff || q1 == 0.0 || q2 == 0.0) {
        return 0.0;
    }
    const double rEff = std::max(r, kElecMinR);
    // Distance-dependent dielectric epsilon(r) = 4r.
    return (kCoulombConst * q1 * q2 / 4.0) * (1.0 / (rEff * rEff) - 1.0 / (cutoff * cutoff));
}

inline double PairHBondShifted(double r, const AtomFFParam& p1, const AtomFFParam& p2) {
    if (r >= kHbondCutoff || r < kHbondMinR || !CanFormHBond(p1.hbondRole, p2.hbondRole)) {
        return 0.0;
    }
    const double epsHb = (p1.chargedPolar || p2.chargedPolar) ? 2.5 : 1.5;
    auto rawHb = [&](double d) -> double {
        const double x = kHbondR0 / d;
        const double x2 = x * x;
        const double x4 = x2 * x2;
        const double x10 = x4 * x4 * x2;
        const double x12 = x10 * x2;
        return epsHb * (5.0 * x12 - 6.0 * x10);
    };
    const double e = rawHb(r) - rawHb(kHbondCutoff);
    return (e < 0.0) ? e : 0.0;
}

inline double PairEEF1Solv(double r, const AtomFFParam& p1, const AtomFFParam& p2) {
    if (r >= kSolvCutoff) {
        return 0.0;
    }
    const double rEff = std::max(r, kSolvMinR);
    const double invR2 = 1.0 / (rEff * rEff);
    const double d1 = (rEff - p1.rStar) / p1.lambda;
    const double d2 = (rEff - p2.rStar) / p2.lambda;
    const double g1 = (p1.dgFree / p1.lambda) * std::exp(-d1 * d1) * p2.volume;
    const double g2 = (p2.dgFree / p2.lambda) * std::exp(-d2 * d2) * p1.volume;
    return -kSolvPrefactor * invR2 * (g1 + g2);
}

inline EnergyBreakdown PairEnergy(double r,
                                  const AtomFFParam& p1,
                                  const AtomFFParam& p2,
                                  double cutoff) {
    const double rMin = p1.rStar + p2.rStar;
    const double eps = std::sqrt(p1.epsilon * p2.epsilon);
    EnergyBreakdown e;
    e.vdw = PairLJShifted(r, rMin, eps, cutoff);
    e.elec = PairElecShifted(r, p1.charge, p2.charge, cutoff);
    e.hbond = PairHBondShifted(r, p1, p2);
    e.solv = PairEEF1Solv(r, p1, p2);
    return e;
}

struct PreparedAtom {
    double x = 0.0, y = 0.0, z = 0.0;
    AtomFFParam param;
};

struct PreparedResidue {
    char chainID = ' ';
    int resID = 0;
    std::string resName;
    std::string label;
    bool hasFallback = false;
    double cx = 0.0, cy = 0.0, cz = 0.0;
    double boundRadius = 0.0;
    std::vector<PreparedAtom> atoms;
};

struct ChainEvaluation {
    EnergyBreakdown total;
    std::map<std::pair<char, int>, EnergyBreakdown> protResEnergy;
    std::map<std::pair<char, int>, EnergyBreakdown> nucResEnergy;
    std::map<std::pair<char, int>, double> nucInternalVdw;
    std::map<std::pair<char, int>, std::string> protLabels;
    std::map<std::pair<char, int>, std::string> nucLabels;
    std::map<std::pair<char, int>, bool> protFallback;
    std::map<std::pair<char, int>, bool> nucFallback;
    std::set<std::string> unparameterized;
    size_t totalResiduePairs = 0;
    size_t evaluatedResiduePairs = 0;
};

inline bool IsNucleicChain(const Chain& chain) {
    size_t protCount = 0;
    size_t nucCount = 0;
    for (const auto& [resID, res] : chain) {
        if (res.empty() || IsWaterRes(res[0].resName)) {
            continue;
        }
        if (IsStandardProteinRes(res[0].resName)) {
            ++protCount;
        } else if (IsStandardNucleicRes(res[0].resName)) {
            ++nucCount;
        }
    }
    return nucCount > 0 && nucCount >= protCount;
}

inline void PrepareStructure(const Structure& structure,
                             const FFTable& db,
                             std::vector<PreparedResidue>& protResidues,
                             std::vector<PreparedResidue>& nucResidues,
                             std::set<std::string>& unparamOut) {
    protResidues.clear();
    nucResidues.clear();

    for (const auto& [chainID, chain] : structure) {
        const bool isNuc = IsNucleicChain(chain);
        // Check whether this chain is actually a protein chain (skip pure ion/ligand chains).
        bool isProt = false;
        if (!isNuc) {
            for (const auto& [resID, res] : chain) {
                if (!res.empty() && IsStandardProteinRes(res[0].resName)) {
                    isProt = true;
                    break;
                }
            }
        }
        if (!isNuc && !isProt) {
            continue;
        }

        for (const auto& [resID, res] : chain) {
            if (res.empty() || IsWaterRes(res[0].resName)) {
                continue;
            }
            // Skip stray ions/waters placed at the tail of protein/nucleic chains.
            if (isProt && !IsStandardProteinRes(res[0].resName) && res.size() <= 1) {
                continue;
            }

            PreparedResidue pr;
            pr.chainID = chainID;
            pr.resID = resID;
            pr.resName = res[0].resName;
            pr.label = pr.resName + ":" + std::string(1, chainID) + ":" + std::to_string(resID);

            double sx = 0.0, sy = 0.0, sz = 0.0;
            for (const auto& atom : res) {
                if (IsHydrogen(atom.atomName) || IsWaterRes(atom.resName)) {
                    continue;
                }
                bool fb = false;
                const AtomFFParam& p = LookupParam(db, atom, fb);
                if (fb) {
                    pr.hasFallback = true;
                }
                pr.atoms.push_back({atom.x, atom.y, atom.z, p});
                sx += atom.x;
                sy += atom.y;
                sz += atom.z;
            }
            if (pr.atoms.empty()) {
                continue;
            }
            const double invN = 1.0 / static_cast<double>(pr.atoms.size());
            pr.cx = sx * invN;
            pr.cy = sy * invN;
            pr.cz = sz * invN;
            double maxR2 = 0.0;
            for (const auto& a : pr.atoms) {
                const double dx = a.x - pr.cx;
                const double dy = a.y - pr.cy;
                const double dz = a.z - pr.cz;
                maxR2 = std::max(maxR2, dx * dx + dy * dy + dz * dz);
            }
            pr.boundRadius = std::sqrt(maxR2);

            if (pr.hasFallback) {
                unparamOut.insert(pr.label);
            }

            if (isNuc) {
                nucResidues.push_back(std::move(pr));
            } else {
                protResidues.push_back(std::move(pr));
            }
        }
    }
}

inline ChainEvaluation ScoreComplex(const Structure& structure,
                                    const FFTable& db,
                                    const std::set<std::pair<char, int>>& mutatedResidues,
                                    double cutoff) {
    ChainEvaluation eval;
    std::vector<PreparedResidue> protResidues;
    std::vector<PreparedResidue> nucResidues;
    PrepareStructure(structure, db, protResidues, nucResidues, eval.unparameterized);

    const double cutoffSq = cutoff * cutoff;

    for (const auto& pRes : protResidues) {
        const auto pk = std::make_pair(pRes.chainID, pRes.resID);
        eval.protLabels[pk] = pRes.label;
        eval.protFallback[pk] = pRes.hasFallback;
    }
    for (const auto& nRes : nucResidues) {
        const auto nk = std::make_pair(nRes.chainID, nRes.resID);
        eval.nucLabels[nk] = nRes.label;
        eval.nucFallback[nk] = nRes.hasFallback;
    }

    // Protein-Nucleic Acid interface energy with exact residue bounding-sphere pruning.
    for (const auto& pRes : protResidues) {
        const auto pk = std::make_pair(pRes.chainID, pRes.resID);
        for (const auto& nRes : nucResidues) {
            ++eval.totalResiduePairs;
            const double dcx = pRes.cx - nRes.cx;
            const double dcy = pRes.cy - nRes.cy;
            const double dcz = pRes.cz - nRes.cz;
            const double sphereLim = cutoff + pRes.boundRadius + nRes.boundRadius;
            if (dcx * dcx + dcy * dcy + dcz * dcz > sphereLim * sphereLim) {
                continue;
            }
            ++eval.evaluatedResiduePairs;

            EnergyBreakdown pairSum;
            bool anyContact = false;
            for (const auto& a1 : pRes.atoms) {
                for (const auto& a2 : nRes.atoms) {
                    const double dx = a1.x - a2.x;
                    const double dy = a1.y - a2.y;
                    const double dz = a1.z - a2.z;
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 >= cutoffSq) {
                        continue;
                    }
                    anyContact = true;
                    pairSum += PairEnergy(std::sqrt(r2), a1.param, a2.param, cutoff);
                }
            }
            if (anyContact) {
                const auto nk = std::make_pair(nRes.chainID, nRes.resID);
                eval.total += pairSum;
                eval.protResEnergy[pk] += pairSum;
                eval.nucResEnergy[nk] += pairSum;
            }
        }
    }

    // Local nucleic-acid steric vdW around mutated bases (captures base-pair/stacking clashes).
    for (const auto& mRes : nucResidues) {
        const auto mk = std::make_pair(mRes.chainID, mRes.resID);
        if (!mutatedResidues.count(mk)) {
            continue;
        }
        double vdwLocal = 0.0;
        for (const auto& oRes : nucResidues) {
            if (oRes.chainID == mRes.chainID && oRes.resID == mRes.resID) {
                continue;
            }
            const bool isSeqNeighbor = (oRes.chainID == mRes.chainID &&
                                        std::abs(oRes.resID - mRes.resID) == 1);
            const double dcx = mRes.cx - oRes.cx;
            const double dcy = mRes.cy - oRes.cy;
            const double dcz = mRes.cz - oRes.cz;
            const double sphereLim = cutoff + mRes.boundRadius + oRes.boundRadius;
            if (dcx * dcx + dcy * dcy + dcz * dcz > sphereLim * sphereLim) {
                continue;
            }
            for (const auto& a1 : mRes.atoms) {
                for (const auto& a2 : oRes.atoms) {
                    const double dx = a1.x - a2.x;
                    const double dy = a1.y - a2.y;
                    const double dz = a1.z - a2.z;
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 >= cutoffSq) {
                        continue;
                    }
                    const double r = std::sqrt(r2);
                    // Exclude covalently bonded phosphodiester junction between adjacent nucleotides.
                    if (isSeqNeighbor && r < 2.1) {
                        continue;
                    }
                    const double rMin = a1.param.rStar + a2.param.rStar;
                    const double eps = std::sqrt(a1.param.epsilon * a2.param.epsilon);
                    vdwLocal += PairLJShifted(r, rMin, eps, cutoff);
                }
            }
        }
        eval.nucInternalVdw[mk] = vdwLocal;
    }

    return eval;
}

} // namespace detail

inline bool VerifyStandardResidueCharges(std::ostream* log = nullptr) {
    const detail::FFTable db = detail::BuildDefaultFFTable();
    bool ok = true;
    auto checkRes = [&](const std::string& res, double expected) {
        auto it = db.find(res);
        if (it == db.end()) {
            ok = false;
            return;
        }
        double sum = 0.0;
        for (const auto& [atomName, param] : it->second) {
            if (atomName == "O1P" || atomName == "O2P" || atomName == "C5M" || atomName == "OXT") {
                continue; // Exclude duplicate legacy aliases
            }
            sum += param.charge;
        }
        if (std::fabs(sum - expected) > 1e-6) {
            ok = false;
            if (log) {
                (*log) << "[Energy] Charge conservation mismatch for " << res
                       << ": got " << sum << ", expected " << expected << "\n";
            }
        }
    };

    for (const char* aa : {"ALA", "VAL", "LEU", "ILE", "PRO", "PHE", "TYR", "TRP",
                           "SER", "THR", "CYS", "CYX", "MET", "MSE", "ASN", "GLN",
                           "GLY", "HIS", "HIE", "HSE", "HID", "HSD"}) {
        checkRes(aa, 0.0);
    }
    for (const char* aa : {"ARG", "LYS", "HIP", "HSP"}) {
        checkRes(aa, 1.0);
    }
    for (const char* aa : {"ASP", "GLU"}) {
        checkRes(aa, -1.0);
    }
    for (const char* na : {"DA", "DG", "DC", "DT", "A", "G", "C", "U"}) {
        checkRes(na, -1.0);
    }
    return ok;
}

inline EnergyReport EvaluateInterfaceEnergy(const Structure& originalStructure,
                                            const Structure& mutatedStructure,
                                            const std::set<std::pair<char, int>>& mutatedResidues,
                                            const EnergyConfig& config = {}) {
    const auto t0 = std::chrono::steady_clock::now();

    detail::FFTable db = detail::BuildDefaultFFTable();
    size_t customLoaded = detail::LoadCustomParamsFile(config.customParamsPath, db);

    const detail::ChainEvaluation origEval =
        detail::ScoreComplex(originalStructure, db, mutatedResidues, config.cutoff);
    const detail::ChainEvaluation mutEval =
        detail::ScoreComplex(mutatedStructure, db, mutatedResidues, config.cutoff);

    const auto t1 = std::chrono::steady_clock::now();

    EnergyReport report;
    report.origTotal = origEval.total;
    report.mutTotal = mutEval.total;
    report.deltaTotal = mutEval.total - origEval.total;
    report.totalResiduePairs = mutEval.totalResiduePairs;
    report.evaluatedResiduePairs = mutEval.evaluatedResiduePairs;
    report.elapsedMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    report.cutoff = config.cutoff;
    report.customParamsPath = config.customParamsPath;
    report.customAtomsLoaded = customLoaded;
    report.origUnparameterized.assign(origEval.unparameterized.begin(), origEval.unparameterized.end());
    report.mutUnparameterized.assign(mutEval.unparameterized.begin(), mutEval.unparameterized.end());

    // Per mutated nucleic acid site delta
    for (const auto& mk : mutatedResidues) {
        EnergyBreakdown eo = origEval.nucResEnergy.count(mk) ? origEval.nucResEnergy.at(mk) : EnergyBreakdown{};
        EnergyBreakdown em = mutEval.nucResEnergy.count(mk) ? mutEval.nucResEnergy.at(mk) : EnergyBreakdown{};
        std::string origLbl = origEval.nucLabels.count(mk) ? origEval.nucLabels.at(mk) : "";
        std::string mutLbl = mutEval.nucLabels.count(mk) ? mutEval.nucLabels.at(mk) : "";
        std::string label;
        if (!origLbl.empty() && !mutLbl.empty() && origLbl != mutLbl) {
            label = origLbl + " -> " + mutLbl;
        } else {
            label = !mutLbl.empty() ? mutLbl : origLbl;
        }
        if (label.empty()) {
            continue;
        }
        double localOrig = origEval.nucInternalVdw.count(mk) ? origEval.nucInternalVdw.at(mk) : 0.0;
        double localMut = mutEval.nucInternalVdw.count(mk) ? mutEval.nucInternalVdw.at(mk) : 0.0;
        bool fb = (origEval.nucFallback.count(mk) && origEval.nucFallback.at(mk)) ||
                  (mutEval.nucFallback.count(mk) && mutEval.nucFallback.at(mk));
        report.mutatedSiteDeltas.push_back({label, eo, em, em - eo, localMut - localOrig, fb});
    }

    // Protein interface residue decomposition (Top-10 by |deltaTotal|)
    std::set<std::pair<char, int>> protKeys;
    for (const auto& [k, _] : origEval.protResEnergy) protKeys.insert(k);
    for (const auto& [k, _] : mutEval.protResEnergy) protKeys.insert(k);

    std::vector<ResidueDelta> protDeltas;
    for (const auto& pk : protKeys) {
        EnergyBreakdown eo = origEval.protResEnergy.count(pk) ? origEval.protResEnergy.at(pk) : EnergyBreakdown{};
        EnergyBreakdown em = mutEval.protResEnergy.count(pk) ? mutEval.protResEnergy.at(pk) : EnergyBreakdown{};
        EnergyBreakdown diff = em - eo;
        if (std::fabs(diff.total()) < 0.05 &&
            std::fabs(diff.vdw) < 0.05 &&
            std::fabs(diff.elec) < 0.05 &&
            std::fabs(diff.hbond) < 0.05 &&
            std::fabs(diff.solv) < 0.05) {
            continue;
        }
        std::string lbl = mutEval.protLabels.count(pk) ? mutEval.protLabels.at(pk)
                                                       : (origEval.protLabels.count(pk) ? origEval.protLabels.at(pk) : "");
        bool fb = (origEval.protFallback.count(pk) && origEval.protFallback.at(pk)) ||
                  (mutEval.protFallback.count(pk) && mutEval.protFallback.at(pk));
        protDeltas.push_back({lbl, eo, em, diff, 0.0, fb});
    }

    std::sort(protDeltas.begin(), protDeltas.end(), [](const ResidueDelta& a, const ResidueDelta& b) {
        return std::fabs(a.delta.total()) > std::fabs(b.delta.total());
    });
    if (protDeltas.size() > 10) {
        protDeltas.resize(10);
    }
    report.topProteinResidues = std::move(protDeltas);

    return report;
}

inline void PrintEnergySummary(const EnergyReport& report, std::ostream& out = std::cout) {
    const double prunedPct = (report.totalResiduePairs > 0)
        ? 100.0 * static_cast<double>(report.totalResiduePairs - report.evaluatedResiduePairs) /
              static_cast<double>(report.totalResiduePairs)
        : 0.0;

    out << std::fixed << std::setprecision(2);
    out << "[Energy] Protein-Nucleic Acid Interface Energy (kcal/mol, cutoff="
        << std::setprecision(1) << report.cutoff << " A):\n";
    out << std::setprecision(2);
    out << "  Original : total=" << report.origTotal.total()
        << " (vdW=" << report.origTotal.vdw
        << ", Elec=" << report.origTotal.elec
        << ", HBond=" << report.origTotal.hbond
        << ", Solv=" << report.origTotal.solv << ")\n";
    out << "  Mutated  : total=" << report.mutTotal.total()
        << " (vdW=" << report.mutTotal.vdw
        << ", Elec=" << report.mutTotal.elec
        << ", HBond=" << report.mutTotal.hbond
        << ", Solv=" << report.mutTotal.solv << ")\n";
    out << "  Delta    : total=" << std::showpos << report.deltaTotal.total()
        << " (vdW=" << report.deltaTotal.vdw
        << ", Elec=" << report.deltaTotal.elec
        << ", HBond=" << report.deltaTotal.hbond
        << ", Solv=" << report.deltaTotal.solv << ")" << std::noshowpos << "\n";
    out << "  Pruning  : " << report.evaluatedResiduePairs << "/" << report.totalResiduePairs
        << " residue pairs evaluated (" << std::setprecision(1) << prunedPct
        << "% pruned) in " << std::setprecision(2) << report.elapsedMs << " ms\n";

    if (report.customAtomsLoaded > 0) {
        out << "  Params   : loaded " << report.customAtomsLoaded
            << " custom atom entries from " << report.customParamsPath << "\n";
    }
    if (!report.origUnparameterized.empty() || !report.mutUnparameterized.empty()) {
        std::set<std::string> allUnparam(report.origUnparameterized.begin(), report.origUnparameterized.end());
        allUnparam.insert(report.mutUnparameterized.begin(), report.mutUnparameterized.end());
        out << "  Warning  : unparameterized HETATM residue(s) used safe LJ/EEF1 fallback (q=0, hbond=None): ";
        bool first = true;
        for (const auto& s : allUnparam) {
            if (!first) out << ", ";
            out << s;
            first = false;
        }
        out << ". Supply GAFF2/RESP parameters via --params <file> for full electrostatics.\n";
    }

    if (!report.topProteinResidues.empty()) {
        out << "  Top Protein Residue Contributions (|dE|):\n";
        out << std::setprecision(2) << std::showpos;
        for (const auto& r : report.topProteinResidues) {
            out << "    " << std::left << std::setw(12) << r.label << std::right
                << " dTotal=" << std::setw(7) << r.delta.total()
                << " (vdW=" << r.delta.vdw
                << ", Elec=" << r.delta.elec
                << ", HBond=" << r.delta.hbond
                << ", Solv=" << r.delta.solv << ")\n";
        }
        out << std::noshowpos;
    }
}

} // namespace NucEnergy
