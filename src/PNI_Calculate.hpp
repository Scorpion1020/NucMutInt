#pragma once

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "EnergyScorer.hpp"
#include "tinyxml2.h"

struct Clash {
    std::string mutatedAtom;
    std::string neighborAtom;
    double distance;
    double vdwSum;
};

struct Interaction {
    std::string proteinRes;
    std::string ligandRes;
    std::string distance;
    std::string angle;

    // Deduplicate and diff by residue pair so minor coordinate noise does not create false diffs.
    bool operator<(const Interaction& other) const {
        return std::tie(proteinRes, ligandRes) < std::tie(other.proteinRes, other.ligandRes);
    }

    std::string toString() const {
        std::string s = proteinRes + " <-> " + ligandRes;
        if (!distance.empty() && distance != "-") {
            s += " [dist: " + distance;
            if (!angle.empty() && angle != "-") {
                s += ", angle: " + angle;
            }
            s += "]";
        }
        return s;
    }
};

using InteractionMap = std::map<std::string, std::set<Interaction>>;

inline const std::vector<std::string> interactionTypes = {
    "hydrogen_bonds",
    "pi_stacks",
    "pi_cation_interactions",
    "salt_bridges",
    "hydrophobic_interactions",
    "water_bridges"
};

inline bool involvesChain(const Interaction& inter, char chainID) {
    if (chainID == '\0') {
        return false;
    }
    const std::string token = std::string(":") + chainID + ":";
    return inter.proteinRes.find(token) != std::string::npos ||
           inter.ligandRes.find(token) != std::string::npos;
}

inline InteractionMap parseReport(const std::string& xmlPath) {
    InteractionMap result;
    tinyxml2::XMLDocument doc;
    if (doc.LoadFile(xmlPath.c_str()) != tinyxml2::XML_SUCCESS) {
        std::cerr << "Failed to load " << xmlPath << std::endl;
        return result;
    }

    tinyxml2::XMLElement* report = doc.FirstChildElement("report");
    if (!report) {
        return result;
    }

    for (tinyxml2::XMLElement* site = report->FirstChildElement("bindingsite");
         site;
         site = site->NextSiblingElement("bindingsite")) {
        tinyxml2::XMLElement* interactionsElem = site->FirstChildElement("interactions");
        if (!interactionsElem) {
            continue;
        }

        for (const std::string& type : interactionTypes) {
            tinyxml2::XMLElement* container = interactionsElem->FirstChildElement(type.c_str());
            if (!container) {
                continue;
            }

            for (tinyxml2::XMLElement* item = container->FirstChildElement();
                 item;
                 item = item->NextSiblingElement()) {
                auto getText = [item](const char* tag) -> const char* {
                    tinyxml2::XMLElement* elem = item->FirstChildElement(tag);
                    return (elem && elem->GetText()) ? elem->GetText() : nullptr;
                };

                const char* restype = getText("restype");
                const char* reschain = getText("reschain");
                const char* resnr = getText("resnr");

                const char* ligtype = getText("restype_lig");
                const char* ligchain = getText("reschain_lig");
                const char* lignr = getText("resnr_lig");

                if (!restype || !reschain || !resnr || !ligtype || !ligchain || !lignr) {
                    continue;
                }

                std::string distStr = "-";
                std::string angleStr = "-";

                if (type == "hydrogen_bonds") {
                    const char* dHA = getText("dist_h-a");
                    const char* dDA = getText("dist_d-a");
                    const char* ang = getText("don_angle");
                    if (dHA && dDA) {
                        distStr = std::string(dHA) + " A (H-A) / " + dDA + " A (D-A)";
                    } else if (dDA) {
                        distStr = std::string(dDA) + " A (D-A)";
                    }
                    if (ang) {
                        angleStr = std::string(ang) + " deg";
                    }
                } else if (type == "water_bridges") {
                    const char* dAW = getText("dist_a-w");
                    const char* dDW = getText("dist_d-w");
                    const char* ang = getText("don_angle");
                    if (dAW && dDW) {
                        distStr = std::string(dAW) + " A (A-W) / " + dDW + " A (D-W)";
                    }
                    if (ang) {
                        angleStr = std::string(ang) + " deg";
                    }
                } else if (type == "pi_stacks") {
                    const char* cd = getText("centdist");
                    const char* ang = getText("angle");
                    const char* stackType = getText("type");
                    if (cd) {
                        distStr = std::string(cd) + " A";
                    }
                    if (ang) {
                        angleStr = std::string(ang) + " deg";
                        if (stackType) {
                            angleStr += std::string(" (") + stackType + ")";
                        }
                    }
                } else {
                    const char* d = getText("dist");
                    if (d) {
                        distStr = std::string(d) + " A";
                    }
                }

                Interaction inter{
                    std::string(restype) + ":" + reschain + ":" + resnr,
                    std::string(ligtype) + ":" + ligchain + ":" + lignr,
                    distStr,
                    angleStr
                };
                result[type].insert(inter);
            }
        }
    }

    return result;
}

inline void compareInteractionsByType(const InteractionMap& ori,
                                      const InteractionMap& mut,
                                      char copiedChainID) {
    static const std::set<Interaction> emptySet;
    for (const auto& type : interactionTypes) {
        const auto& oriSet = ori.count(type) ? ori.at(type) : emptySet;
        const auto& mutSet = mut.count(type) ? mut.at(type) : emptySet;

        std::cout << "=== " << type << " ===" << std::endl;

        std::cout << "  Lost:" << std::endl;
        for (const auto& inter : oriSet) {
            if (!mutSet.count(inter) && !involvesChain(inter, copiedChainID)) {
                std::cout << "    " << inter.toString() << std::endl;
            }
        }

        std::cout << "  Gained:" << std::endl;
        for (const auto& inter : mutSet) {
            if (!oriSet.count(inter) && !involvesChain(inter, copiedChainID)) {
                std::cout << "    " << inter.toString() << std::endl;
            }
        }

        std::cout << std::endl;
    }
}

inline bool runPlip(const std::string& pdb, const std::string& outdir) {
    std::error_code ec;
    std::filesystem::create_directories(outdir, ec);

#ifdef _WIN32
    const std::string nullRedirect = " > NUL 2>&1";
#else
    const std::string nullRedirect = " > /dev/null 2>&1";
#endif

    const std::string cmd = "plip -f \"" + pdb + "\" -x -o \"" + outdir + "\"" + nullRedirect;
    std::cout << "[PLIP] Running: " << cmd << std::endl;
    const int ret = std::system(cmd.c_str());
    if (ret != 0) {
        std::cerr << "[PLIP] Warning: command exited with code " << ret
                  << ". Ensure PLIP is installed and available on PATH." << std::endl;
        return false;
    }
    return true;
}

inline void writeInteractionsToMarkdown(const InteractionMap& ori,
                                        const InteractionMap& mut,
                                        char copiedChainID,
                                        const std::string& markdownOutputPath,
                                        const std::vector<Clash>& clashes = {},
                                        const NucEnergy::EnergyReport* energyReport = nullptr,
                                        bool plipAvailable = true) {
    std::ofstream markdownFile(markdownOutputPath);
    if (!markdownFile.is_open()) {
        std::cerr << "Failed to open Markdown file for writing: " << markdownOutputPath << std::endl;
        return;
    }

    static const std::set<Interaction> emptySet;
    markdownFile << "# Interaction & Energy Difference Report\n\n";

    markdownFile << "## Steric Clash Check\n\n";
    if (clashes.empty()) {
        markdownFile << "_No severe steric clashes detected on mutated bases._\n\n";
    } else {
        markdownFile << "| Mutated Atom | Neighbor Atom | Distance (A) | VdW Sum (A) |\n";
        markdownFile << "| :--- | :--- | :---: | :---: |\n";
        markdownFile << std::fixed << std::setprecision(2);
        for (const auto& c : clashes) {
            markdownFile << "| `" << c.mutatedAtom << "` | `" << c.neighborAtom
                         << "` | " << c.distance << " | " << c.vdwSum << " |\n";
        }
        markdownFile << "\n";
    }

    if (energyReport) {
        const double prunedPct = (energyReport->totalResiduePairs > 0)
            ? 100.0 * static_cast<double>(energyReport->totalResiduePairs - energyReport->evaluatedResiduePairs) /
                  static_cast<double>(energyReport->totalResiduePairs)
            : 0.0;

        markdownFile << "## Interface Energy Evaluation\n\n";
        markdownFile << "_Model: heavy-atom united-atom scoring (kcal/mol) combining soft-core shifted AMBER LJ 12-6 (`vdW`), "
                        "distance-dependent Coulomb electrostatics (`eps(r)=4r`), directional 12-10 D-A hydrogen bonds (`H-Bond`), "
                        "and EEF1 Gaussian implicit desolvation (`Solv`)._\n\n";

        markdownFile << std::fixed << std::setprecision(2);
        markdownFile << "| State | vdW | Elec | H-Bond | Solv | Total |\n";
        markdownFile << "| :--- | :---: | :---: | :---: | :---: | :---: |\n";
        markdownFile << "| Original | " << energyReport->origTotal.vdw
                     << " | " << energyReport->origTotal.elec
                     << " | " << energyReport->origTotal.hbond
                     << " | " << energyReport->origTotal.solv
                     << " | " << energyReport->origTotal.total() << " |\n";
        markdownFile << "| Mutated | " << energyReport->mutTotal.vdw
                     << " | " << energyReport->mutTotal.elec
                     << " | " << energyReport->mutTotal.hbond
                     << " | " << energyReport->mutTotal.solv
                     << " | " << energyReport->mutTotal.total() << " |\n";
        markdownFile << std::showpos
                     << "| **Delta (Mut - Ori)** | **" << energyReport->deltaTotal.vdw
                     << "** | **" << energyReport->deltaTotal.elec
                     << "** | **" << energyReport->deltaTotal.hbond
                     << "** | **" << energyReport->deltaTotal.solv
                     << "** | **" << energyReport->deltaTotal.total() << "** |\n"
                     << std::noshowpos << "\n";

        markdownFile << "- **Cutoff**: " << std::setprecision(1) << energyReport->cutoff
                     << " A | **Spatial Pruning**: " << energyReport->evaluatedResiduePairs << "/"
                     << energyReport->totalResiduePairs << " residue pairs evaluated ("
                     << prunedPct << "% pruned) | **Runtime**: "
                     << std::setprecision(2) << energyReport->elapsedMs << " ms\n";

        if (energyReport->customAtomsLoaded > 0) {
            markdownFile << "- **Custom Parameters**: loaded " << energyReport->customAtomsLoaded
                         << " atom entries from `" << energyReport->customParamsPath << "`\n";
        }

        if (!energyReport->origUnparameterized.empty() || !energyReport->mutUnparameterized.empty()) {
            std::set<std::string> allUnparam(energyReport->origUnparameterized.begin(),
                                             energyReport->origUnparameterized.end());
            allUnparam.insert(energyReport->mutUnparameterized.begin(),
                              energyReport->mutUnparameterized.end());
            markdownFile << "- **Non-Standard Residue Fallback Notice**: `";
            bool first = true;
            for (const auto& r : allUnparam) {
                if (!first) markdownFile << "`, `";
                markdownFile << r;
                first = false;
            }
            markdownFile << "` used element-level LJ/EEF1 fallback with `charge = 0` and `hbond = None` "
                            "to avoid fabricating unverified electrostatics. Provide GAFF2/RESP parameters via "
                            "`--params <file>` (see `data/nonstandard_example.dat`) for accurate scoring.\n";
        }
        markdownFile << "\n";

        if (!energyReport->mutatedSiteDeltas.empty()) {
            markdownFile << "### Mutated Site Energy Changes\n\n";
            markdownFile << "| Mutated Site | d_vdW | d_Elec | d_HBond | d_Solv | d_Total (P-NA) | Local NA d_vdW |\n";
            markdownFile << "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |\n";
            markdownFile << std::fixed << std::setprecision(2) << std::showpos;
            for (const auto& s : energyReport->mutatedSiteDeltas) {
                markdownFile << "| `" << s.label << "` | " << s.delta.vdw
                             << " | " << s.delta.elec
                             << " | " << s.delta.hbond
                             << " | " << s.delta.solv
                             << " | " << s.delta.total()
                             << " | " << s.localNucVdwDelta << " |\n";
            }
            markdownFile << std::noshowpos << "\n";
        }

        if (!energyReport->topProteinResidues.empty()) {
            markdownFile << "### Top Protein Residue Energy Contributions (|d_Total|)\n\n";
            markdownFile << "| Protein Residue | d_vdW | d_Elec | d_HBond | d_Solv | d_Total |\n";
            markdownFile << "| :--- | :---: | :---: | :---: | :---: | :---: |\n";
            markdownFile << std::fixed << std::setprecision(2) << std::showpos;
            for (const auto& r : energyReport->topProteinResidues) {
                markdownFile << "| `" << r.label << "` | " << r.delta.vdw
                             << " | " << r.delta.elec
                             << " | " << r.delta.hbond
                             << " | " << r.delta.solv
                             << " | " << r.delta.total() << " |\n";
            }
            markdownFile << std::noshowpos << "\n";
        }
    }

    markdownFile << "## Non-Covalent Interaction Changes\n\n";
    if (!plipAvailable) {
        markdownFile << "_PLIP interaction analysis was skipped or did not complete. "
                        "Install PLIP on `PATH` and rerun without `--no-plip` to include 6-class interaction diffs._\n";
        markdownFile.close();
        std::cout << "Report successfully written to " << markdownOutputPath << std::endl;
        return;
    }

    for (const auto& type : interactionTypes) {
        const auto& oriSet = ori.count(type) ? ori.at(type) : emptySet;
        const auto& mutSet = mut.count(type) ? mut.at(type) : emptySet;

        std::vector<const Interaction*> lost;
        std::vector<const Interaction*> gained;

        for (const auto& inter : oriSet) {
            if (!mutSet.count(inter) && !involvesChain(inter, copiedChainID)) {
                lost.push_back(&inter);
            }
        }
        for (const auto& inter : mutSet) {
            if (!oriSet.count(inter) && !involvesChain(inter, copiedChainID)) {
                gained.push_back(&inter);
            }
        }

        markdownFile << "### " << type << "\n\n";
        if (lost.empty() && gained.empty()) {
            markdownFile << "_No changes._\n\n";
            continue;
        }

        markdownFile << "| Status | Protein Residue | Ligand / Nucleic Acid | Distance | Angle |\n";
        markdownFile << "| :--- | :--- | :--- | :--- | :--- |\n";
        for (const auto* inter : lost) {
            markdownFile << "| Lost | `" << inter->proteinRes << "` | `" << inter->ligandRes
                         << "` | " << inter->distance << " | " << inter->angle << " |\n";
        }
        for (const auto* inter : gained) {
            markdownFile << "| Gained | `" << inter->proteinRes << "` | `" << inter->ligandRes
                         << "` | " << inter->distance << " | " << inter->angle << " |\n";
        }
        markdownFile << "\n";
    }

    markdownFile.close();
    std::cout << "Report successfully written to " << markdownOutputPath << std::endl;
}
