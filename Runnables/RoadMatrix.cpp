#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "../DataStructures/Geometry/CoordinateTree.h"
#include "../DataStructures/Geometry/Point.h"
#include "../DataStructures/Graph/Graph.h"

#include "../Algorithms/CH/CH.h"
#include "../Algorithms/CH/Query/CHQuery.h"

#include "../Helpers/Assert.h"
#include "../Helpers/Console/CommandLineParser.h"
#include "../Helpers/String/String.h"
#include "../Helpers/Types.h"

struct Place {
    std::string name;
    double latitude;
    double longitude;
};

// A points file is one `id,lat,lon` per line (no header) — the shape Matrix reads.
inline std::vector<Place> readPoints(const std::string& path) {
    std::vector<Place> points;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const std::vector<std::string> f = String::split(line, ',');
        points.push_back({f[0], std::stod(f[1]), std::stod(f[2])});
    }
    return points;
}

// One-to-many travel time on a road contraction hierarchy: each origin to every
// destination, snapped to the nearest road vertex. A road network is
// time-independent (no timetable), so the single travel time fills all three
// percentile columns — the same CSV `Matrix` emits, so the car/bike/walk modes
// read through UltraClient exactly like transit. Args: `-graph` (the road graph
// with coordinates, for snapping), `-ch` (its contraction hierarchy),
// `-originsFile`, `-destsFile`, `-out`.
int main(int argc, char** argv) {
    CommandLineParser clp(argc, argv);
    checkAsserts();

    const TransferGraph graph(clp.value<std::string>("graph"));
    CH::CH ch(clp.value<std::string>("ch"));
    CH::Query<> query(ch);

    // A k-d tree over the road vertices snaps each point in O(log V) instead of
    // the brute-force O(V); at GB scale (millions of vertices) that is the
    // difference between an hours-long matrix and a seconds-long one. The CH
    // preserves the graph's vertex ids, so a snap over `graph` indexes `ch`.
    std::vector<Geometry::Point> coordinates;
    coordinates.reserve(graph.numVertices());
    for (size_t v = 0; v < graph.numVertices(); ++v)
        coordinates.push_back(graph[Coordinates][Vertex(v)]);
    const CoordinateTree<> tree(coordinates);

    const auto snap = [&](const double lat, const double lon) -> Vertex {
        Geometry::Point q;
        q.latitude = lat;
        q.longitude = lon;
        return tree.getNearestNeighbor(q);
    };

    // Serve mode: load + snap the destination set once, then answer one origin
    // per stdin line. Query: "<lat> <lon> <maxtime_min>" (road is
    // time-independent); reply: "<dest_id> <minutes>" per destination within
    // maxtime, then a lone ".". Empty line or "quit" exits.
    if (clp.isSet("serve")) {
        const std::vector<Place> destinations = readPoints(clp.value<std::string>("destsFile"));
        std::vector<Vertex> destVertex;
        destVertex.reserve(destinations.size());
        for (const Place& d : destinations)
            destVertex.push_back(snap(d.latitude, d.longitude));

        std::cout << "READY" << std::endl;
        std::string line;
        while (std::getline(std::cin, line)) {
            if (line.empty() || line == "quit") break;
            std::istringstream qline(line);
            double lat, lon;
            int maxTime;
            if (!(qline >> lat >> lon >> maxTime)) {
                std::cout << "." << std::endl;  // malformed query → empty field
                continue;
            }
            const Vertex source = snap(lat, lon);
            for (size_t j = 0; j < destinations.size(); ++j) {
                query.run(source, destVertex[j]);
                const int seconds = query.getDistance();
                if (seconds >= INFTY) continue;
                const int minutes = (seconds + 30) / 60;
                if (minutes <= maxTime) std::cout << destinations[j].name << " " << minutes << "\n";
            }
            std::cout << "." << std::endl;  // end-of-field marker (flushes)
        }
        return 0;
    }

    const std::vector<Place> origins = readPoints(clp.value<std::string>("originsFile"));
    const std::vector<Place> destinations = readPoints(clp.value<std::string>("destsFile"));
    std::vector<Vertex> destVertex;
    destVertex.reserve(destinations.size());
    for (const Place& d : destinations)
        destVertex.push_back(snap(d.latitude, d.longitude));

    std::ofstream out(clp.value<std::string>("out"));
    out << "from_id,to_id,travel_time_p25,travel_time_p50,travel_time_p75\n";
    for (const Place& origin : origins) {
        const Vertex source = snap(origin.latitude, origin.longitude);
        for (size_t j = 0; j < destinations.size(); ++j) {
            out << origin.name << "," << destinations[j].name << ",";
            query.run(source, destVertex[j]);
            const int seconds = query.getDistance();
            if (seconds >= INFTY) {
                out << ",,\n";  // unreachable → empty percentile cells (NaN)
            } else {
                const int minutes = (seconds + 30) / 60;  // nearest minute
                out << minutes << "," << minutes << "," << minutes << "\n";
            }
        }
    }
    std::cout << "wrote road matrix: " << origins.size() << " origins x "
              << destinations.size() << " destinations" << std::endl;
    return 0;
}
