#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "EnergyScorer.hpp"
#include "PNI_Calculate.hpp"
#include "Structure.hpp"

using namespace std;
using namespace Eigen;
namespace fs = std::filesystem;

vector<Clash> DetectStericClashes(const Structure& structure,
                                  const set<pair<char, int>>& mutatedResidues,
                                  double clashFactor = 0.70) {
    static const set<string> backboneAtoms = {
        "P", "OP1", "OP2", "O2'", "O3'", "O5'", "C1'", "C2'", "C3'", "C4'", "C5'", "O4'"
    };

    vector<Clash> clashes;
    for (const auto& [mChain, mResID] : mutatedResidues) {
        auto chainIt = structure.find(mChain);
        if (chainIt == structure.end()) continue;
        auto resIt = chainIt->second.find(mResID);
        if (resIt == chainIt->second.end()) continue;

        for (const auto& mAtom : resIt->second) {
            if (IsHydrogen(mAtom.atomName) || backboneAtoms.count(mAtom.atomName)) {
                continue;
            }
            const double r1 = GetVdwRadius(mAtom);

            for (const auto& [oChain, chain] : structure) {
                for (const auto& [oResID, oRes] : chain) {
                    if (oChain == mChain && oResID == mResID) {
                        continue;
                    }
                    for (const auto& oAtom : oRes) {
                        if (IsHydrogen(oAtom.atomName) || IsWaterRes(oAtom.resName)) {
                            continue;
                        }
                        const double dx = mAtom.x - oAtom.x;
                        const double dy = mAtom.y - oAtom.y;
                        const double dz = mAtom.z - oAtom.z;
                        const double distSq = dx * dx + dy * dy + dz * dz;
                        if (distSq > 20.0) {
                            continue;
                        }
                        const double vdwSum = r1 + GetVdwRadius(oAtom);
                        const double dist = sqrt(distSq);
                        if (dist < clashFactor * vdwSum) {
                            clashes.push_back({FormatAtomLabel(mAtom), FormatAtomLabel(oAtom), dist, vdwSum});
                        }
                    }
                }
            }
        }
    }

    sort(clashes.begin(), clashes.end(), [](const Clash& a, const Clash& b) {
        return a.distance < b.distance;
    });
    return clashes;
}

map<string, Residue> baseResDB;

fs::path ResolveTemplatePath(const char* argv0) {
    vector<fs::path> candidates = {
        fs::path("data") / "nucleicacid.dat",
        fs::path("nucleicacid.dat")
    };

    if (argv0) {
        error_code ec;
        fs::path exeDir = fs::weakly_canonical(fs::path(argv0), ec).parent_path();
        if (!exeDir.empty()) {
            candidates.push_back(exeDir / "data" / "nucleicacid.dat");
            candidates.push_back(exeDir / "nucleicacid.dat");
            candidates.push_back(exeDir.parent_path() / "data" / "nucleicacid.dat");
        }
    }

    for (const auto& candidate : candidates) {
        if (fs::exists(candidate)) {
            return candidate;
        }
    }
    return fs::path("data") / "nucleicacid.dat";
}

bool LoadBaseResidue(const fs::path& dataPath) {
    ifstream file(dataPath);
    if (!file) {
        cerr << "Failed to open base template file: " << dataPath << endl;
        return false;
    }

    string line;
    int lineCount = 0;

    while (getline(file, line)) {
        lineCount++;
        if (trim(line).empty()) {
            continue;
        }
        istringstream line_ss(line);
        Atom atomParam{};
        if (line_ss >> atomParam.atomName >> atomParam.resName >> atomParam.x >> atomParam.y >> atomParam.z) {
            atomParam.element = InferElement("", atomParam.atomName, atomParam.resName, "ATOM");
            baseResDB[atomParam.resName].push_back(atomParam);
        } else {
            cerr << "Invalid line in " << dataPath.filename() << ": " << lineCount << "." << endl;
        }
    }

    if (baseResDB.empty()) {
        cerr << "Error: No base residues loaded from " << dataPath << endl;
        return false;
    }

    return true;
}

void HelixFromTmpl(Structure& structure,
                   const string& chainID,
                   int resID_begin,
                   int resID_end,
                   const string& seq,
                   const string& hetAlignSugar = "",
                   const string& hetAlignBase = "") {
    string fullSeq = ToUpperAscii(seq);

    if (chainID.empty() || structure.find(chainID[0]) == structure.end()) {
        cerr << "Error: Chain '" << chainID << "' not found in structure." << endl;
        return;
    }

    const vector<string> backboneAtoms = {
        "P", "OP1", "OP2", "O2'", "O3'", "O5'", "C1'", "C2'", "C3'", "C4'", "C5'", "O4'"
    };

    auto& chain = structure[chainID[0]];

    bool isDNA = false;
    for (const auto& [rID, res] : chain) {
        if (!res.empty() && res[0].resName.find('D') != string::npos) {
            isDNA = true;
            break;
        }
    }

    for (size_t i = 0; i < fullSeq.size(); ++i) {
        int resID = resID_begin + static_cast<int>(i);
        if (resID > resID_end) {
            break;
        }

        auto resIt = chain.find(resID);
        if (resIt == chain.end() || resIt->second.empty()) {
            cerr << "Warning: Residue " << chainID << resID << " not found in structure, skipping." << endl;
            continue;
        }
        auto& residue = resIt->second;

        string targetBase(1, fullSeq[i]);
        auto tmplIt = baseResDB.find(targetBase);
        if (tmplIt == baseResDB.end() || tmplIt->second.empty()) {
            cerr << "Error: Base template not found for '" << targetBase << "', skipping residue " << resID << "." << endl;
            continue;
        }
        const Residue& baseTmpl = tmplIt->second;

        // Preserve sugar-phosphate backbone atoms (keep origSerial so CONECT to neighbors remains intact).
        Residue newResidue;
        string newResName = isDNA ? ("D" + targetBase) : targetBase;

        for (const auto& atom : residue) {
            if (find(backboneAtoms.begin(), backboneAtoms.end(), atom.atomName) != backboneAtoms.end()) {
                Atom copiedAtom = atom;
                copiedAtom.resName = newResName;
                copiedAtom.atomType = "ATOM";
                copiedAtom.element = InferElement(copiedAtom.element, copiedAtom.atomName, newResName, "ATOM");
                newResidue.push_back(copiedAtom);
            }
        }

        // Compute original base plane normal vector n1.
        vector<Atom> origBaseAtoms;
        bool isOrigPurine = (residue[0].resName == "DA" || residue[0].resName == "DG" ||
                             residue[0].resName == "A" || residue[0].resName == "G");
        vector<string> origBaseAtomNames = isOrigPurine
                                               ? vector<string>{"N9", "C4", "C5"}
                                               : vector<string>{"N1", "C2", "N3"};
        for (const string& atomName : origBaseAtomNames) {
            for (const auto& atom : residue) {
                if (atom.atomName == atomName) {
                    origBaseAtoms.push_back(atom);
                    break;
                }
            }
        }
        if (origBaseAtoms.size() < 3) {
            cerr << "Warning: Not enough base atoms to define plane for residue " << resID << ", skipping." << endl;
            continue;
        }

        Vector3d v1(origBaseAtoms[1].x - origBaseAtoms[0].x,
                    origBaseAtoms[1].y - origBaseAtoms[0].y,
                    origBaseAtoms[1].z - origBaseAtoms[0].z);
        Vector3d v2(origBaseAtoms[2].x - origBaseAtoms[0].x,
                    origBaseAtoms[2].y - origBaseAtoms[0].y,
                    origBaseAtoms[2].z - origBaseAtoms[0].z);
        Vector3d n1 = v1.cross(v2).normalized();

        // Compute template base plane normal vector n2 and rotation R1 aligning n2 -> n1.
        vector<Atom> newBaseAtoms;
        bool isTmplPurine = (baseTmpl[0].resName == "A" || baseTmpl[0].resName == "G");
        vector<string> newBaseAtomNames = isTmplPurine
                                              ? vector<string>{"N9", "C4", "C5"}
                                              : vector<string>{"N1", "C2", "N3"};
        for (const string& atomName : newBaseAtomNames) {
            for (const auto& atom : baseTmpl) {
                if (atom.atomName == atomName) {
                    newBaseAtoms.push_back(atom);
                    break;
                }
            }
        }
        if (newBaseAtoms.size() < 3) {
            cerr << "Warning: Not enough base atoms in template for " << targetBase << ", skipping." << endl;
            continue;
        }

        Vector3d nv1(newBaseAtoms[1].x - newBaseAtoms[0].x,
                     newBaseAtoms[1].y - newBaseAtoms[0].y,
                     newBaseAtoms[1].z - newBaseAtoms[0].z);
        Vector3d nv2(newBaseAtoms[2].x - newBaseAtoms[0].x,
                     newBaseAtoms[2].y - newBaseAtoms[0].y,
                     newBaseAtoms[2].z - newBaseAtoms[0].z);
        Vector3d n2 = nv1.cross(nv2).normalized();
        Matrix3d R1 = Quaterniond::FromTwoVectors(n2, n1).toRotationMatrix();

        // Check for non-standard HETATM residue; use --het-align or prompt interactively.
        bool isHet = false;
        for (const Atom& atom : residue) {
            if (atom.atomType == "HETATM") {
                isHet = true;
                break;
            }
        }

        string atom1 = "C1'";
        string atom2 = isOrigPurine ? "N9" : "N1";
        if (isHet) {
            if (!hetAlignSugar.empty() && !hetAlignBase.empty()) {
                atom1 = hetAlignSugar;
                atom2 = hetAlignBase;
                cout << "Residue " << chainID << resID
                     << " is HETATM; using --het-align " << atom1 << ":" << atom2 << "." << endl;
            } else {
                cout << "Residue " << chainID << resID
                     << " is HETATM. Enter two atom names for glycosidic bond alignment:" << endl;
                cout << "First atom (on sugar): ";
                cin >> atom1;
                cout << "Second atom (on base): ";
                cin >> atom2;
            }
        }

        Atom* origC1 = nullptr;
        Atom* origGlycosidicAtom = nullptr;
        for (auto& atom : residue) {
            if (atom.atomName == atom1) {
                origC1 = &atom;
                break;
            }
        }
        for (auto& atom : residue) {
            if (atom.atomName == atom2) {
                origGlycosidicAtom = &atom;
                break;
            }
        }
        if (!origC1 || !origGlycosidicAtom) {
            cerr << "Warning: Missing alignment atoms (" << atom1 << ", " << atom2
                 << ") for residue " << chainID << resID << ", skipping." << endl;
            continue;
        }

        Vector3d oldC1(origC1->x, origC1->y, origC1->z);
        Vector3d oldGlycosidicAtom(origGlycosidicAtom->x, origGlycosidicAtom->y, origGlycosidicAtom->z);

        // Locate template glycosidic bond atoms.
        string glycosidicAtomTmpl = isTmplPurine ? "N9" : "N1";
        bool foundTmplC1 = false;
        bool foundTmplGly = false;
        Vector3d newC1 = Vector3d::Zero();
        Vector3d newGlycosidicAtom = Vector3d::Zero();
        for (const auto& atom : baseTmpl) {
            if (atom.atomName == "C1'") {
                newC1 = Vector3d(atom.x, atom.y, atom.z);
                foundTmplC1 = true;
            } else if (atom.atomName == glycosidicAtomTmpl) {
                newGlycosidicAtom = Vector3d(atom.x, atom.y, atom.z);
                foundTmplGly = true;
            }
        }
        if (!foundTmplC1 || !foundTmplGly) {
            cerr << "Warning: Missing glycosidic atoms in template for " << targetBase << ", skipping." << endl;
            continue;
        }

        // Compute in-plane rotation R2 to align glycosidic bond vectors.
        Vector3d oldGlycosidicVector = (oldGlycosidicAtom - oldC1).normalized();
        Vector3d newGlycosidicVector = (newGlycosidicAtom - newC1).normalized();
        Vector3d newGlyVecRotated = R1 * newGlycosidicVector;

        auto ProjectOntoPlane = [](const Vector3d& v, const Vector3d& normal) {
            return (v - v.dot(normal) * normal).normalized();
        };
        Vector3d newGlycosidicProj = ProjectOntoPlane(newGlyVecRotated, n1);
        Vector3d oldGlycosidicProj = ProjectOntoPlane(oldGlycosidicVector, n1);

        double cos_theta = newGlycosidicProj.dot(oldGlycosidicProj);
        double sin_theta = n1.dot(newGlycosidicProj.cross(oldGlycosidicProj));
        double angle2 = atan2(sin_theta, cos_theta);
        Matrix3d R2 = AngleAxisd(angle2, n1).toRotationMatrix();

        // Combine rotation and translation.
        Matrix3d R = R2 * R1;
        Vector3d translation = oldC1 - R * newC1;

        for (const auto& atom : baseTmpl) {
            if (atom.atomName == "C1'") {
                continue;
            }
            Atom newAtom = atom;
            Vector3d coord(atom.x, atom.y, atom.z);
            Vector3d newCoord = R * coord + translation;
            newAtom.atomType = "ATOM";
            newAtom.origSerial = 0; // Replaced base atom has no original CONECT entry
            newAtom.element = InferElement("", newAtom.atomName, newResName, "ATOM");
            newAtom.x = newCoord.x();
            newAtom.y = newCoord.y();
            newAtom.z = newCoord.z();
            newAtom.chainID = chainID[0];
            newAtom.resID = resID;
            newAtom.resName = newResName;
            newResidue.push_back(newAtom);
        }

        chain[resID] = newResidue;
        cout << "Residue " << chainID << resID << " has " << newResidue.size()
             << " atoms after replacement." << endl;
    }
}

bool HasHETATM(const Structure& structure) {
    for (const auto& [chainID, chain] : structure) {
        bool isNucleicAcid = false;
        for (const auto& [resID, residue] : chain) {
            if (!residue.empty() && IsStandardNucleicRes(residue[0].resName)) {
                isNucleicAcid = true;
                break;
            }
        }
        if (!isNucleicAcid) {
            continue;
        }
        for (const auto& [resID, residue] : chain) {
            if (!residue.empty() && !IsWaterRes(residue[0].resName) &&
                residue[0].atomType == "HETATM") {
                return true;
            }
        }
    }
    return false;
}

char GetAvailableChainID(const Structure& structure) {
    set<char> used;
    for (const auto& [chainID, _] : structure) {
        used.insert(chainID);
    }
    for (char c = 'A'; c <= 'Z'; ++c) {
        if (!used.count(c)) return c;
    }
    for (char c = 'a'; c <= 'z'; ++c) {
        if (!used.count(c)) return c;
    }
    return 'X';
}

string CreatePLIPPDB(const Structure& structure,
                     const ConectMap& origConect,
                     char newChain,
                     const string& filename) {
    Structure modified = structure;
    ConectMap augConect = origConect;

    int maxSerial = 0;
    for (const auto& [chainID, chain] : structure) {
        for (const auto& [resID, residue] : chain) {
            for (const auto& atom : residue) {
                if (atom.origSerial > maxSerial) {
                    maxSerial = atom.origSerial;
                }
            }
        }
    }
    int nextSerial = maxSerial + 1;

    for (const auto& [chainID, chain] : structure) {
        bool isNucleicAcid = false;
        for (const auto& [resID, residue] : chain) {
            if (!residue.empty() && IsStandardNucleicRes(residue[0].resName)) {
                isNucleicAcid = true;
                break;
            }
        }
        if (!isNucleicAcid) {
            continue;
        }

        for (const auto& [resID, residue] : chain) {
            if (residue.empty() || IsWaterRes(residue[0].resName) ||
                residue[0].atomType != "HETATM") {
                continue;
            }
            // Remap internal CONECT bonds onto the duplicated HETATM residue so OpenBabel
            // perceives ring aromaticity and bond orders on the standalone PLIP ligand chain.
            map<int, int> cloneSerialMap;
            for (const auto& atom : residue) {
                Atom newAtom = atom;
                newAtom.chainID = newChain;
                newAtom.resID = atom.resID;
                if (atom.origSerial > 0) {
                    int clonedId = nextSerial++;
                    cloneSerialMap[atom.origSerial] = clonedId;
                    newAtom.origSerial = clonedId;
                }
                modified[newChain][atom.resID].push_back(newAtom);
            }
            for (const auto& [origSrc, clonedSrc] : cloneSerialMap) {
                auto it = origConect.find(origSrc);
                if (it == origConect.end()) {
                    continue;
                }
                for (int origDst : it->second) {
                    auto dstIt = cloneSerialMap.find(origDst);
                    if (dstIt != cloneSerialMap.end()) {
                        augConect[clonedSrc].push_back(dstIt->second);
                    }
                }
            }
        }
    }

    ofstream out(filename);
    if (!out) {
        return "";
    }
    WritePDB(modified, out, &augConect);
    return filename;
}

void PrintUsage(const char* prog) {
    cerr << "Usage: " << prog << " <pdb_file> (<chainID> <resID_begin> <resID_end> <sequence>) ... [options]\n"
         << "Options:\n"
         << "  --params <file>                Load custom FF parameters for non-standard residues\n"
         << "  --cutoff <float>               Non-bonded interaction cutoff in Angstrom (default: 10.0)\n"
         << "  --het-align <sugar>:<base>     Non-interactive glycosidic bond atoms for HETATM replacement\n"
         << "  --no-plip                      Skip external PLIP analysis\n"
         << "  --no-energy                    Skip interface energy evaluation\n"
         << "Example 1: " << prog << " examples/1emh.pdb B 2 6 ACGAT\n"
         << "Example 2: " << prog << " examples/1emh.pdb B 5 5 A --het-align \"C1':C5\" --params data/nonstandard_example.dat\n"
         << "Example 3: " << prog << " template.pdb A 1 8 ACGTACGT B 10 12 CGT" << endl;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        PrintUsage(argv[0]);
        return 1;
    }

    vector<string> positional;
    NucEnergy::EnergyConfig energyConfig;
    string hetAlignSugar;
    string hetAlignBase;
    bool runPlipFlag = true;
    bool runEnergyFlag = true;

    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            PrintUsage(argv[0]);
            return 0;
        } else if (arg == "--params") {
            if (i + 1 >= argc) {
                cerr << "Error: --params requires a file path." << endl;
                return 1;
            }
            energyConfig.customParamsPath = argv[++i];
        } else if (arg == "--cutoff") {
            if (i + 1 >= argc) {
                cerr << "Error: --cutoff requires a numeric value." << endl;
                return 1;
            }
            try {
                energyConfig.cutoff = stod(argv[++i]);
                if (energyConfig.cutoff <= 2.0) {
                    cerr << "Error: --cutoff must be > 2.0 A." << endl;
                    return 1;
                }
            } catch (const exception&) {
                cerr << "Error: invalid numeric value for --cutoff." << endl;
                return 1;
            }
        } else if (arg == "--het-align") {
            if (i + 1 >= argc) {
                cerr << "Error: --het-align requires <sugarAtom>:<baseAtom>." << endl;
                return 1;
            }
            string spec = argv[++i];
            size_t colon = spec.find(':');
            if (colon == string::npos || colon == 0 || colon + 1 >= spec.size()) {
                cerr << "Error: --het-align must use format <sugarAtom>:<baseAtom> (e.g. C1':C5)." << endl;
                return 1;
            }
            hetAlignSugar = trim(spec.substr(0, colon));
            hetAlignBase = trim(spec.substr(colon + 1));
        } else if (arg == "--no-plip") {
            runPlipFlag = false;
        } else if (arg == "--no-energy") {
            runEnergyFlag = false;
        } else {
            positional.push_back(arg);
        }
    }

    if (positional.size() < 5 || ((positional.size() - 1) % 4 != 0)) {
        PrintUsage(argv[0]);
        return 1;
    }

    fs::path inputPath = positional[0];
    ConectMap origConect;
    Structure structure = ParsePDB(inputPath.string(), &origConect);
    Structure originalStructure = structure;

    if (structure.empty()) {
        cerr << "Error: No structure data found in " << inputPath.filename() << "." << endl;
        return 1;
    }

    fs::path dataPath = ResolveTemplatePath(argv[0]);
    if (!LoadBaseResidue(dataPath)) {
        cerr << "Error: Failed to load base residue templates." << endl;
        return 1;
    }

    string suffix;
    set<pair<char, int>> mutatedResidues;
    for (size_t i = 1; i < positional.size(); i += 4) {
        string chainID = positional[i];
        int resID_begin = stoi(positional[i + 1]);
        int resID_end = stoi(positional[i + 2]);
        string seq = positional[i + 3];

        if (chainID.size() != 1) {
            cerr << "Error: Invalid chain ID '" << chainID << "' (must be a single character)." << endl;
            return 1;
        }
        if (resID_begin > resID_end || (resID_end - resID_begin + 1) != static_cast<int>(seq.size())) {
            cerr << "Error: Sequence length does not match the residue range for chain " << chainID << "." << endl;
            return 1;
        }

        suffix += "_" + chainID + "_" + to_string(resID_begin) + "_" + to_string(resID_end) + "_" + seq;
        HelixFromTmpl(structure, chainID, resID_begin, resID_end, seq, hetAlignSugar, hetAlignBase);
        for (int r = resID_begin; r <= resID_end; ++r) {
            mutatedResidues.insert({chainID[0], r});
        }
    }

    fs::path outputPath = inputPath.stem().string() + suffix + inputPath.extension().string();
    ofstream outfile(outputPath);
    if (!outfile) {
        cerr << "Error: Failed to create output file " << outputPath << "!" << endl;
        return 1;
    }
    WritePDB(structure, outfile, &origConect);
    outfile.close();
    cout << "Mutated PDB file generated as " << outputPath.filename() << "." << endl;

    vector<Clash> clashes = DetectStericClashes(structure, mutatedResidues);
    if (clashes.empty()) {
        cout << "[Clash Check] No severe steric clashes detected on mutated bases." << endl;
    } else {
        cout << "[Clash Check] Warning: " << clashes.size()
             << " steric clash(es) detected (dist < 0.70 * VdW sum):" << endl;
        for (const auto& c : clashes) {
            cout << "  " << c.mutatedAtom << " <-> " << c.neighborAtom
                 << " (" << fixed << setprecision(2) << c.distance
                 << " A, VdW sum: " << c.vdwSum << " A)" << endl;
        }
    }

    NucEnergy::EnergyReport energyReport;
    const NucEnergy::EnergyReport* energyReportPtr = nullptr;
    if (runEnergyFlag) {
        energyReport = NucEnergy::EvaluateInterfaceEnergy(
            originalStructure, structure, mutatedResidues, energyConfig);
        NucEnergy::PrintEnergySummary(energyReport);
        energyReportPtr = &energyReport;
    }

    string outdir = outputPath.string() + "_outputFolder";
    error_code ec;
    fs::create_directories(outdir, ec);

    bool origHasHet = HasHETATM(originalStructure);
    bool mutHasHet = HasHETATM(structure);
    char copiedChain = (origHasHet || mutHasHet) ? GetAvailableChainID(structure) : '\0';

    bool plipOk = false;
    InteractionMap oriMap;
    InteractionMap mutMap;

    if (runPlipFlag) {
        bool plipOrigOk = false;
        if (origHasHet) {
            string tempPDB = CreatePLIPPDB(originalStructure, origConect, copiedChain, inputPath.string() + "_temp.pdb");
            if (tempPDB.empty()) {
                cerr << "Error creating temporary PDB file for PLIP." << endl;
                return 1;
            }
            plipOrigOk = runPlip(tempPDB, outdir + "/original");
            fs::remove(tempPDB);
        } else {
            plipOrigOk = runPlip(inputPath.string(), outdir + "/original");
        }

        bool plipMutOk = false;
        if (mutHasHet) {
            string tempPDB = CreatePLIPPDB(structure, origConect, copiedChain, outputPath.string() + "_temp.pdb");
            if (tempPDB.empty()) {
                cerr << "Error creating temporary PDB file for PLIP." << endl;
                return 1;
            }
            plipMutOk = runPlip(tempPDB, outdir + "/mutated");
            fs::remove(tempPDB);
        } else {
            plipMutOk = runPlip(outputPath.string(), outdir + "/mutated");
        }

        if (plipOrigOk && plipMutOk) {
            oriMap = parseReport(outdir + "/original/report.xml");
            mutMap = parseReport(outdir + "/mutated/report.xml");
            compareInteractionsByType(oriMap, mutMap, copiedChain);
            plipOk = true;
        } else {
            cerr << "Skipping interaction comparison because PLIP did not complete successfully." << endl;
        }
    } else {
        cout << "[PLIP] Skipped (--no-plip)." << endl;
    }

    writeInteractionsToMarkdown(
        oriMap, mutMap, copiedChain, outdir + "/report.md", clashes, energyReportPtr, plipOk);

    return 0;
}
