// Instructions on how to run the program:
// g++ -O2 -std=c++17 -o qem_simplify qem_simplify.cpp
// then run:
// ./qem_simplify teapot.obj teapot_out.obj 0.1
// ./qem_simplify stanford-bunny.obj bunny_out.obj 0.1
// ./qem_simplify dragon.obj dragon_out.obj 0.1 
// output file is (name)_out.obj, which can be viewed on https://3dviewer.net/

#include "qem_simplify.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

static bool loadOBJ(const std::string& path, std::vector<Vec3>& verts,
                     std::vector<std::array<int, 3>>& faces) {
    std::ifstream in(path);
    if (!in) { std::cerr << "failed to open " << path << "\n"; return false; }
    std::string line;
    while (std::getline(in, line)) {
        if (line.size() < 2) continue;
        std::istringstream ss(line);
        std::string tag;
        ss >> tag;
        if (tag == "v") {
            double x, y, z;
            ss >> x >> y >> z;
            verts.emplace_back(x, y, z);
        } else if (tag == "f") {
            std::array<int, 3> f{};
            std::string tok;
            for (int i = 0; i < 3; ++i) {
                ss >> tok;
                int idx = std::stoi(tok.substr(0, tok.find('/')));
                f[i] = (idx > 0) ? (idx - 1) : (static_cast<int>(verts.size()) + idx);
            }
            faces.push_back(f);
        }
    }
    return true;
}

static bool saveOBJ(const std::string& path, const std::vector<Vec3>& verts,
                     const std::vector<std::array<int, 3>>& faces) {
    std::ofstream out(path);
    if (!out) { std::cerr << "failed to open " << path << " for writing\n"; return false; }
    out << "# QEM-simplified mesh (qem_simplify.cpp)\n";
    for (auto& v : verts) out << "v " << v.x << " " << v.y << " " << v.z << "\n";
    for (auto& f : faces)
        out << "f " << (f[0] + 1) << " " << (f[1] + 1) << " " << (f[2] + 1) << "\n";
    return true;
}

static void removeUnreferencedVertices(std::vector<Vec3>& verts,
                                        std::vector<std::array<int, 3>>& faces) {
    std::vector<bool> referenced(verts.size(), false);
    for (auto& f : faces) for (int v : f) referenced[v] = true;

    std::vector<int> remap(verts.size(), -1);
    std::vector<Vec3> newVerts;
    for (size_t i = 0; i < verts.size(); ++i) {
        if (!referenced[i]) continue;
        remap[i] = static_cast<int>(newVerts.size());
        newVerts.push_back(verts[i]);
    }
    for (auto& f : faces) for (int& v : f) v = remap[v];
    verts.swap(newVerts);
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "usage: " << argv[0] << " input.obj output.obj [ratio=0.5]\n"
                  << "  ratio = fraction of faces to KEEP (e.g. 0.1 = 90% reduction)\n";
        return 1;
    }
    std::string inputPath = argv[1];
    std::string outputPath = argv[2];
    double ratio = (argc >= 4) ? std::stod(argv[3]) : 0.5;

    std::vector<Vec3> verts;
    std::vector<std::array<int, 3>> faces;
    if (!loadOBJ(inputPath, verts, faces)) return 1;
    removeUnreferencedVertices(verts, faces);

    std::cout << "input:  " << verts.size() << " vertices, " << faces.size() << " faces\n";

    int targetFaces = std::max(4, static_cast<int>(faces.size() * ratio));

    auto t0 = std::chrono::high_resolution_clock::now();
    QEMSimplifier simplifier(verts, faces);
    auto [newVerts, newFaces] = simplifier.simplify(targetFaces);
    auto t1 = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    saveOBJ(outputPath, newVerts, newFaces);

    std::cout << "output: " << newVerts.size() << " vertices, " << newFaces.size() << " faces  ("
              << elapsed << "s, target ratio " << ratio << ")\n";
    return 0;
}