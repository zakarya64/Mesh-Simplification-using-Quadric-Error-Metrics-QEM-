#ifndef QEM_SIMPLIFY_HPP
#define QEM_SIMPLIFY_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3() = default;
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    Vec3 cross(const Vec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    double norm() const { return std::sqrt(dot(*this)); }
    Vec3 normalized() const {
        double n = norm();
        return (n < 1e-12) ? Vec3(0, 0, 0) : Vec3(x / n, y / n, z / n);
    }
};

struct Quadric {
    double m[4][4] = {{0}};

    static Quadric fromPlane(double a, double b, double c, double d) {
        double p[4] = {a, b, c, d};
        Quadric q;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                q.m[i][j] = p[i] * p[j];
        return q;
    }

    Quadric operator+(const Quadric& o) const {
        Quadric r;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                r.m[i][j] = m[i][j] + o.m[i][j];
        return r;
    }

    Quadric& operator+=(const Quadric& o) {
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                m[i][j] += o.m[i][j];
        return *this;
    }

    Quadric operator*(double s) const {
        Quadric r;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                r.m[i][j] = m[i][j] * s;
        return r;
    }

    double cost(const Vec3& v) const {
        double vh[4] = {v.x, v.y, v.z, 1.0};
        double result = 0.0;
        for (int i = 0; i < 4; ++i) {
            double row = 0.0;
            for (int j = 0; j < 4; ++j) row += m[i][j] * vh[j];
            result += vh[i] * row;
        }
        return result;
    }
};

inline Quadric facePlaneQuadric(const Vec3& v0, const Vec3& v1, const Vec3& v2) {
    Vec3 n = (v1 - v0).cross(v2 - v0);
    double len = n.norm();
    if (len < 1e-12) return Quadric{};  
    n = n * (1.0 / len);
    double d = -n.dot(v0);
    return Quadric::fromPlane(n.x, n.y, n.z, d);
}

inline bool solve3x3(const double A[3][3], const double b[3], Vec3& out) {
    double det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
                 A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
                 A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
    if (std::fabs(det) < 1e-10) return false;

    auto detWithCol = [&](int col) {
        double M[3][3];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                M[i][j] = (j == col) ? b[i] : A[i][j];
        return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
               M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
               M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
    };

    out.x = detWithCol(0) / det;
    out.y = detWithCol(1) / det;
    out.z = detWithCol(2) / det;
    return true;
}

inline uint64_t edgeKey(int a, int b) {
    if (a > b) std::swap(a, b);
    return (static_cast<uint64_t>(a) << 32) | static_cast<uint32_t>(b);
}

struct Face {
    std::array<int, 3> v;
    bool alive = true;
};

class QEMSimplifier {
public:
    QEMSimplifier(std::vector<Vec3> vertices, std::vector<std::array<int, 3>> faceList)
        : vertices_(std::move(vertices)) {
        faces_.reserve(faceList.size());
        for (auto& f : faceList) faces_.push_back(Face{f, true});

        vertFaces_.resize(vertices_.size());
        vertNeighbors_.resize(vertices_.size());
        alive_.assign(vertices_.size(), true);
        quadrics_.assign(vertices_.size(), Quadric{});

        for (size_t fi = 0; fi < faces_.size(); ++fi) {
            for (int v : faces_[fi].v) vertFaces_[v].insert(static_cast<int>(fi));
        }
        for (auto& f : faces_) {
            auto& v = f.v;
            addNeighbor(v[0], v[1]); addNeighbor(v[1], v[2]); addNeighbor(v[2], v[0]);
        }

        initQuadrics();
        addBoundaryQuadrics();
        initHeap();
    }
    std::pair<std::vector<Vec3>, std::vector<std::array<int, 3>>> simplify(int targetFaces) {
        long aliveFaces = static_cast<long>(faces_.size());
        while (aliveFaces > targetFaces && !heap_.empty()) {
            HeapEntry e = heap_.top();
            heap_.pop();

            if (!alive_[e.a] || !alive_[e.b]) continue;
            auto it = edgeVersion_.find(edgeKey(e.a, e.b));
            if (it == edgeVersion_.end() || it->second != e.version) continue;
            if (vertNeighbors_[e.a].find(e.b) == vertNeighbors_[e.a].end()) continue;

            aliveFaces -= collapseEdge(e.a, e.b, e.pos);
        }
        return extractMesh();
    }

private:
    struct HeapEntry {
        double cost;
        int a, b;
        int version;
        Vec3 pos;
        bool operator>(const HeapEntry& o) const { return cost > o.cost; } 
    };

    std::vector<Vec3> vertices_;
    std::vector<Face> faces_;
    std::vector<std::unordered_set<int>> vertFaces_;
    std::vector<std::unordered_set<int>> vertNeighbors_;
    std::vector<bool> alive_;
    std::vector<Quadric> quadrics_;
    std::unordered_map<uint64_t, int> edgeVersion_;
    std::priority_queue<HeapEntry, std::vector<HeapEntry>, std::greater<HeapEntry>> heap_;

    void addNeighbor(int a, int b) {
        vertNeighbors_[a].insert(b);
        vertNeighbors_[b].insert(a);
    }

    void initQuadrics() {
        for (auto& f : faces_) {
            Quadric k = facePlaneQuadric(vertices_[f.v[0]], vertices_[f.v[1]], vertices_[f.v[2]]);
            for (int v : f.v) quadrics_[v] += k;
        }
    }
    void addBoundaryQuadrics(double weight = 1000.0) {
        std::unordered_map<uint64_t, int> edgeCount;
        std::unordered_map<uint64_t, int> edgeFace;
        for (size_t fi = 0; fi < faces_.size(); ++fi) {
            auto& v = faces_[fi].v;
            int pairs[3][2] = {{v[0], v[1]}, {v[1], v[2]}, {v[2], v[0]}};
            for (auto& pr : pairs) {
                uint64_t key = edgeKey(pr[0], pr[1]);
                edgeCount[key]++;
                edgeFace[key] = static_cast<int>(fi);
            }
        }
        for (auto& [key, count] : edgeCount) {
            if (count != 1) continue;  
            int a = static_cast<int>(key >> 32);
            int b = static_cast<int>(key & 0xffffffffu);
            int fi = edgeFace[key];
            auto& fv = faces_[fi].v;
            Vec3 faceNormal = (vertices_[fv[1]] - vertices_[fv[0]])
                                   .cross(vertices_[fv[2]] - vertices_[fv[0]]);
            double fn = faceNormal.norm();
            if (fn < 1e-12) continue;
            faceNormal = faceNormal * (1.0 / fn);

            Vec3 va = vertices_[a], vb = vertices_[b];
            Vec3 edgeDir = vb - va;
            double elen = edgeDir.norm();
            if (elen < 1e-12) continue;
            edgeDir = edgeDir * (1.0 / elen);

            Vec3 planeNormal = edgeDir.cross(faceNormal);
            double pn = planeNormal.norm();
            if (pn < 1e-12) continue;
            planeNormal = planeNormal * (1.0 / pn);
            double d = -planeNormal.dot(va);

            Quadric k = Quadric::fromPlane(planeNormal.x, planeNormal.y, planeNormal.z, d) * weight;
            quadrics_[a] += k;
            quadrics_[b] += k;
        }
    }

    Vec3 optimalPosition(const Quadric& q, int va, int vb) const {
        double A[3][3] = {{q.m[0][0], q.m[0][1], q.m[0][2]},
                           {q.m[1][0], q.m[1][1], q.m[1][2]},
                           {q.m[2][0], q.m[2][1], q.m[2][2]}};
        double b[3] = {-q.m[0][3], -q.m[1][3], -q.m[2][3]};
        Vec3 out;
        if (solve3x3(A, b, out)) return out;
        Vec3 candidates[3] = {vertices_[va], vertices_[vb],
                               (vertices_[va] + vertices_[vb]) * 0.5};
        int bestIdx = 0;
        double bestCost = q.cost(candidates[0]);
        for (int i = 1; i < 3; ++i) {
            double c = q.cost(candidates[i]);
            if (c < bestCost) { bestCost = c; bestIdx = i; }
        }
        return candidates[bestIdx];
    }

    void pushEdge(int a, int b) {
        uint64_t key = edgeKey(a, b);
        int version = edgeVersion_[key] + 1;
        edgeVersion_[key] = version;
        Quadric qsum = quadrics_[a] + quadrics_[b];
        Vec3 pos = optimalPosition(qsum, a, b);
        double cost = qsum.cost(pos);
        int lo = std::min(a, b), hi = std::max(a, b);
        heap_.push(HeapEntry{cost, lo, hi, version, pos});
    }

    void initHeap() {
        std::unordered_set<uint64_t> seen;
        for (size_t a = 0; a < vertNeighbors_.size(); ++a) {
            for (int b : vertNeighbors_[a]) {
                uint64_t key = edgeKey(static_cast<int>(a), b);
                if (seen.count(key)) continue;
                seen.insert(key);
                edgeVersion_[key] = 0;
                int lo = std::min(static_cast<int>(a), b), hi = std::max(static_cast<int>(a), b);
                Quadric qsum = quadrics_[lo] + quadrics_[hi];
                Vec3 pos = optimalPosition(qsum, lo, hi);
                double cost = qsum.cost(pos);
                heap_.push(HeapEntry{cost, lo, hi, 0, pos});
            }
        }
    }
    int collapseEdge(int a, int b, const Vec3& newPos) {
        int removed = 0;

        std::vector<int> shared;
        for (int fi : vertFaces_[a])
            if (vertFaces_[b].count(fi)) shared.push_back(fi);
        for (int fi : shared) {
            if (faces_[fi].alive) { faces_[fi].alive = false; ++removed; }
        }

        for (int fi : vertFaces_[b]) {
            if (!faces_[fi].alive) continue;
            for (int& v : faces_[fi].v) if (v == b) v = a;
            vertFaces_[a].insert(fi);
        }
        vertFaces_[b].clear();

        vertices_[a] = newPos;
        quadrics_[a] += quadrics_[b];

        for (int n : vertNeighbors_[b]) {
            if (n == a) continue;
            vertNeighbors_[n].erase(b);
            vertNeighbors_[n].insert(a);
            vertNeighbors_[a].insert(n);
        }
        vertNeighbors_[a].erase(b);
        vertNeighbors_[b].clear();
        alive_[b] = false;
        for (int n : vertNeighbors_[a]) pushEdge(a, n);

        return removed;
    }

    std::pair<std::vector<Vec3>, std::vector<std::array<int, 3>>> extractMesh() const {
        std::vector<int> remap(vertices_.size(), -1);
        std::vector<Vec3> newVerts;
        for (size_t v = 0; v < vertices_.size(); ++v) {
            if (!alive_[v]) continue;
            remap[v] = static_cast<int>(newVerts.size());
            newVerts.push_back(vertices_[v]);
        }
        std::vector<std::array<int, 3>> newFaces;
        for (auto& f : faces_) {
            if (!f.alive) continue;
            if (f.v[0] == f.v[1] || f.v[1] == f.v[2] || f.v[0] == f.v[2]) continue;
            newFaces.push_back({remap[f.v[0]], remap[f.v[1]], remap[f.v[2]]});
        }
        return {newVerts, newFaces};
    }
};

#endif  