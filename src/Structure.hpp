#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <ostream>
#include <set>
#include <string>
#include <vector>

struct Atom {
    std::string atomType;
    std::string atomName;
    std::string resName;
    std::string element;
    char chainID = ' ';
    int resID = 0;
    int origSerial = 0;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

using Residue = std::vector<Atom>;
using Chain = std::map<int, Residue>;     // Residue ID -> Residue
using Structure = std::map<char, Chain>;  // Chain ID -> Chain
using ConectMap = std::map<int, std::vector<int>>;

inline std::string trim(const std::string& str) {
    size_t first = str.find_first_not_of(" \t\r\n");
    size_t last = str.find_last_not_of(" \t\r\n");
    if (first == std::string::npos || last == std::string::npos) {
        return "";
    }
    return str.substr(first, last - first + 1);
}

inline std::string ToUpperAscii(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return s;
}

inline bool IsHydrogen(const std::string& atomName) {
    if (atomName.empty()) {
        return false;
    }
    if (atomName[0] == 'H') {
        return true;
    }
    return std::isdigit(static_cast<unsigned char>(atomName[0])) &&
           atomName.size() > 1 && atomName[1] == 'H';
}

inline bool IsWaterRes(const std::string& resName) {
    const std::string r = ToUpperAscii(trim(resName));
    return r == "HOH" || r == "WAT" || r == "DOD";
}

inline bool IsStandardProteinRes(const std::string& resName) {
    static const std::set<std::string> proteinRes = {
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY",
        "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER",
        "THR", "TRP", "TYR", "VAL",
        "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "MSE"
    };
    return proteinRes.count(ToUpperAscii(trim(resName))) > 0;
}

inline bool IsStandardNucleicRes(const std::string& resName) {
    static const std::set<std::string> nucRes = {
        "DA", "DT", "DG", "DC",
        "A", "U", "G", "C",
        "ADE", "THY", "GUA", "CYT", "URA"
    };
    return nucRes.count(ToUpperAscii(trim(resName))) > 0;
}

inline std::string NormalizeElement(std::string elem) {
    elem = trim(elem);
    std::string alpha;
    for (char c : elem) {
        if (std::isalpha(static_cast<unsigned char>(c))) {
            alpha += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        }
    }
    if (alpha.size() > 2) {
        alpha.resize(2);
    }
    return alpha;
}

inline std::string InferElement(const std::string& rawElemCol,
                                const std::string& atomName,
                                const std::string& resName,
                                const std::string& atomType) {
    std::string normCol = NormalizeElement(rawElemCol);
    if (!normCol.empty()) {
        return normCol;
    }

    static const std::set<std::string> hetIons = {
        "MG", "ZN", "NA", "CL", "CA", "FE", "MN", "CU", "CO", "NI", "BR", "SE"
    };
    const std::string upRes = ToUpperAscii(trim(resName));
    if (atomType == "HETATM" && hetIons.count(upRes)) {
        return upRes;
    }

    std::string cleanName = trim(atomName);
    size_t idx = 0;
    while (idx < cleanName.size() && std::isdigit(static_cast<unsigned char>(cleanName[idx]))) {
        ++idx;
    }
    if (idx < cleanName.size() && std::isalpha(static_cast<unsigned char>(cleanName[idx]))) {
        return std::string(1, static_cast<char>(std::toupper(static_cast<unsigned char>(cleanName[idx]))));
    }
    return "C";
}

inline std::string FormatElementForPDB(const std::string& elem) {
    std::string norm = NormalizeElement(elem);
    if (norm.empty()) {
        return "C";
    }
    if (norm.size() == 2) {
        // PDB v3.3 uses uppercase right-justified 2-char element symbols (e.g. "CL", "MG", "ZN").
        return norm;
    }
    return norm;
}

inline double GetVdwRadiusByElement(const std::string& elem) {
    const std::string e = NormalizeElement(elem);
    if (e == "C") return 1.70;
    if (e == "N") return 1.55;
    if (e == "O") return 1.52;
    if (e == "P") return 1.80;
    if (e == "S") return 1.80;
    if (e == "F") return 1.47;
    if (e == "CL") return 1.75;
    if (e == "BR") return 1.85;
    if (e == "H") return 1.20;
    if (e == "MG") return 1.73;
    if (e == "ZN") return 1.39;
    if (e == "NA") return 2.27;
    if (e == "CA") return 2.31;
    if (e == "FE") return 2.00;
    if (e == "SE") return 1.90;
    return 1.70;
}

inline double GetVdwRadius(const Atom& atom) {
    if (!atom.element.empty()) {
        return GetVdwRadiusByElement(atom.element);
    }
    return GetVdwRadiusByElement(InferElement("", atom.atomName, atom.resName, atom.atomType));
}

inline std::string FormatAtomLabel(const Atom& atom) {
    return atom.resName + ":" + std::string(1, atom.chainID) + ":" +
           std::to_string(atom.resID) + ":" + atom.atomName;
}

inline Structure ParsePDB(const std::string& filename, ConectMap* conectOut = nullptr) {
    Structure structure;
    std::ifstream file(filename);
    if (!file) {
        std::cerr << "Error: Failed to open PDB file: " << filename << std::endl;
        return structure;
    }

    if (conectOut) {
        conectOut->clear();
    }

    std::string line;
    while (std::getline(file, line)) {
        if (line.size() >= 11 && line.compare(0, 6, "CONECT") == 0) {
            if (conectOut) {
                try {
                    int src = std::stoi(trim(line.substr(6, 5)));
                    auto& nbrs = (*conectOut)[src];
                    for (size_t pos = 11; pos + 5 <= line.size(); pos += 5) {
                        std::string token = trim(line.substr(pos, 5));
                        if (token.empty()) {
                            continue;
                        }
                        int dst = std::stoi(token);
                        if (dst > 0 && std::find(nbrs.begin(), nbrs.end(), dst) == nbrs.end()) {
                            nbrs.push_back(dst);
                        }
                    }
                    // Handle short trailing column at EOF
                    if (line.size() > 11 && (line.size() - 11) % 5 != 0) {
                        size_t remStart = 11 + ((line.size() - 11) / 5) * 5;
                        std::string token = trim(line.substr(remStart));
                        if (!token.empty()) {
                            int dst = std::stoi(token);
                            if (dst > 0 && std::find(nbrs.begin(), nbrs.end(), dst) == nbrs.end()) {
                                nbrs.push_back(dst);
                            }
                        }
                    }
                } catch (const std::exception&) {
                    continue;
                }
            }
            continue;
        }

        if (line.size() < 54) {
            continue;
        }
        if (line.compare(0, 4, "ATOM") == 0 || line.compare(0, 6, "HETATM") == 0) {
            try {
                Atom atom;
                atom.atomType = trim(line.substr(0, 6));
                atom.origSerial = std::stoi(trim(line.substr(6, 5)));
                atom.atomName = trim(line.substr(12, 4));
                atom.resName = trim(line.substr(17, 3));
                atom.chainID = line[21];
                atom.resID = std::stoi(line.substr(22, 4));
                atom.x = std::stod(line.substr(30, 8));
                atom.y = std::stod(line.substr(38, 8));
                atom.z = std::stod(line.substr(46, 8));
                std::string rawElem = (line.size() >= 78) ? line.substr(76, 2)
                                      : (line.size() > 76 ? line.substr(76) : "");
                atom.element = InferElement(rawElem, atom.atomName, atom.resName, atom.atomType);
                structure[atom.chainID][atom.resID].push_back(atom);
            } catch (const std::exception&) {
                continue;
            }
        }
    }
    return structure;
}

inline void WritePDB(const Structure& structure,
                     std::ostream& out,
                     const ConectMap* conect = nullptr) {
    int count = 0;
    std::map<int, int> origToNewSerial;

    for (const auto& [chainID, chain] : structure) {
        for (const auto& [resID, residue] : chain) {
            for (const auto& atom : residue) {
                ++count;
                if (atom.origSerial > 0) {
                    // Only map the first occurrence if an atom was duplicated for PLIP temp chains.
                    origToNewSerial.emplace(atom.origSerial, count);
                }
                std::string elem = FormatElementForPDB(
                    atom.element.empty()
                        ? InferElement("", atom.atomName, atom.resName, atom.atomType)
                        : atom.element);
                out << std::setw(6) << std::left << atom.atomType
                    << std::right << std::setw(5) << count << " "
                    << std::left << std::setw(4) << atom.atomName << std::right << " "
                    << std::setw(3) << atom.resName
                    << " " << atom.chainID
                    << std::setw(4) << atom.resID << "    "
                    << std::fixed << std::setprecision(3)
                    << std::setw(8) << atom.x
                    << std::setw(8) << atom.y
                    << std::setw(8) << atom.z
                    << "  1.00  0.00          "
                    << std::right << std::setw(2) << elem << "\n";
            }
        }
        out << "TER\n";
    }

    if (conect && !conect->empty()) {
        std::map<int, std::vector<int>> remapped;
        for (const auto& [src, dsts] : *conect) {
            auto srcIt = origToNewSerial.find(src);
            if (srcIt == origToNewSerial.end()) {
                continue;
            }
            std::vector<int> mappedDsts;
            for (int dst : dsts) {
                auto dstIt = origToNewSerial.find(dst);
                if (dstIt != origToNewSerial.end() && dstIt->second != srcIt->second) {
                    if (std::find(mappedDsts.begin(), mappedDsts.end(), dstIt->second) == mappedDsts.end()) {
                        mappedDsts.push_back(dstIt->second);
                    }
                }
            }
            if (!mappedDsts.empty()) {
                std::sort(mappedDsts.begin(), mappedDsts.end());
                remapped[srcIt->second] = std::move(mappedDsts);
            }
        }
        for (const auto& [newSrc, newDsts] : remapped) {
            for (size_t i = 0; i < newDsts.size(); i += 4) {
                out << "CONECT" << std::right << std::setw(5) << newSrc;
                for (size_t j = i; j < std::min(i + 4, newDsts.size()); ++j) {
                    out << std::right << std::setw(5) << newDsts[j];
                }
                out << "\n";
            }
        }
    }

    out << "END\n";
}
