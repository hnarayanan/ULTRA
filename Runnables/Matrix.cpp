#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../DataStructures/Container/IndexedSet.h"
#include "../DataStructures/Geometry/CoordinateTree.h"
#include "../DataStructures/Geometry/Point.h"
#include "../DataStructures/Graph/Graph.h"
#include "../DataStructures/RAPTOR/Data.h"
#include "../DataStructures/RAPTOR/Entities/ArrivalLabel.h"
#include "../DataStructures/RAPTOR/Entities/Journey.h"

#include "../Algorithms/CH/CH.h"
#include "../Algorithms/RAPTOR/UPRAPTOR.h"

#include "../Helpers/Assert.h"
#include "../Helpers/Console/CommandLineParser.h"
#include "../Helpers/MultiThreading.h"
#include "../Helpers/String/String.h"
#include "../Helpers/Timer.h"
#include "../Helpers/Types.h"

inline std::string hhmm(const int seconds) noexcept {
    const int m = (seconds % 3600) / 60;
    return std::to_string(seconds / 3600) + ":" + (m < 10 ? "0" : "") + std::to_string(m);
}

struct Destination {
    std::string name;
    double latitude;
    double longitude;
};

// A points file is one `id,lat,lon` per line (no header).
inline std::vector<Destination> readPoints(const std::string& path) {
    std::vector<Destination> points;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const std::vector<std::string> f = String::split(line, ',');
        points.push_back({f[0], std::stod(f[1]), std::stod(f[2])});
    }
    return points;
}

// Linear-interpolated percentile over per-departure travel times (minutes).
inline int percentile(std::vector<int>& xs, const double p) {
    std::sort(xs.begin(), xs.end());
    const double idx = p / 100.0 * (xs.size() - 1);
    const size_t lo = size_t(idx);
    const size_t hi = std::min(lo + 1, xs.size() - 1);
    return int(xs[lo] + (idx - lo) * (xs[hi] - xs[lo]) + 0.5);
}

// One-to-many UP-RAPTOR from one source (a stop id, or -lat/-lon snapped to the
// nearest vertex): reachability bands over all stops, and — with -dests
// "Name@lat,lon;..." — door-to-door travel time to each named destination.
int main(int argc, char** argv) {
    CommandLineParser clp(argc, argv);
    pinThreadToCoreId(clp.value<int>("core", 1));
    checkAsserts();

    RAPTOR::Data raptorData(clp.value<std::string>("raptor"));
    raptorData.useImplicitDepartureBufferTimes();
    raptorData.printInfo();
    const TransferGraph dijkstraGraph(clp.value<std::string>("dijkstra"));
    const CH::CH ch(clp.value<std::string>("ch"));

    // Nearest network vertex to a coordinate, via a k-d tree over the graph's
    // coordinates — O(log V) per snap instead of brute force, so a full
    // 38k-destination matrix snaps in a blink rather than minutes.
    std::vector<Geometry::Point> coordinates;
    coordinates.reserve(dijkstraGraph.numVertices());
    for (size_t v = 0; v < dijkstraGraph.numVertices(); ++v)
        coordinates.push_back(dijkstraGraph[Coordinates][Vertex(v)]);
    const CoordinateTree<> tree(coordinates);
    const auto snap = [&](const double lat, const double lon) -> std::pair<int, double> {
        Geometry::Point q;
        q.latitude = lat;
        q.longitude = lon;
        const Vertex vertex = tree.getNearestNeighbor(q);
        const double km = Geometry::geoDistanceInCM(q, dijkstraGraph[Coordinates][vertex]) / 100000.0;
        return {int(vertex), km};
    };

    // Serve mode: load + snap the destination set and build the matrix once,
    // then answer one origin per stdin line. Query:
    // "<lat> <lon> <departure_sec> <window_sec> <maxtime_min>"; reply:
    // "<dest_id> <minutes>" per destination within maxtime, then a lone ".".
    // Empty line or "quit" exits.
    if (clp.isSet("serve")) {
        const std::vector<Destination> destinations = readPoints(clp.value<std::string>("destsFile"));
        std::vector<Vertex> destVertex;
        destVertex.reserve(destinations.size());
        for (const Destination& d : destinations)
            destVertex.push_back(Vertex(snap(d.latitude, d.longitude).first));

        // RPHAST: the PHAST sweep is over a target graph built from `targets`, so
        // restricting to the queried destinations shrinks it from all GB vertices.
        IndexedSet<false, Vertex> targets(ch.numVertices());
        for (const Vertex v : destVertex) targets.insert(v);
        RAPTOR::UPRAPTOR<0, RAPTOR::NoProfiler> matrix(raptorData, dijkstraGraph, ch, targets, false, true);
        const int samples = std::max(1, clp.value<int>("samples", 3));

        std::cout << "READY" << std::endl;
        std::string line;
        while (std::getline(std::cin, line)) {
            if (line.empty() || line == "quit") break;
            std::istringstream q(line);
            double lat, lon;
            int departure, window, maxTime;
            if (!(q >> lat >> lon >> departure >> window >> maxTime)) {
                std::cout << "." << std::endl;  // malformed query → empty field
                continue;
            }
            const Vertex source = Vertex(snap(lat, lon).first);
            std::vector<std::vector<int>> minutes(destinations.size());
            for (int s = 0; s < samples; ++s) {
                const int dep = departure + (samples > 1 ? s * window / (samples - 1) : 0);
                matrix.run(source, dep);
                for (size_t j = 0; j < destVertex.size(); ++j) {
                    const int arrival = matrix.getEarliestArrivalTime(destVertex[j]);
                    if (arrival < never) minutes[j].push_back((arrival - dep) / 60);
                }
            }
            for (size_t j = 0; j < destinations.size(); ++j) {
                if (minutes[j].empty()) continue;
                const int p50 = percentile(minutes[j], 50);
                if (p50 <= maxTime) std::cout << destinations[j].name << " " << p50 << "\n";
            }
            std::cout << "." << std::endl;  // end-of-field marker (flushes)
        }
        return 0;
    }

    // Matrix mode: every origin × every destination → CSV of percentile
    // travel times (minutes), departures sampled across a window. This is the
    // seam the `commute-time-to-anchor` aggregator drives via UltraClient.
    if (clp.isSet("originsFile") && clp.isSet("destsFile")) {
        const std::vector<Destination> origins = readPoints(clp.value<std::string>("originsFile"));
        const std::vector<Destination> destinations = readPoints(clp.value<std::string>("destsFile"));
        std::vector<Vertex> destVertex;
        destVertex.reserve(destinations.size());
        for (const Destination& d : destinations)
            destVertex.push_back(Vertex(snap(d.latitude, d.longitude).first));

        // RPHAST: the PHAST sweep is over a target graph built from `targets`, so
        // restricting to the queried destinations shrinks it from all GB vertices.
        IndexedSet<false, Vertex> targets(ch.numVertices());
        for (const Vertex v : destVertex) targets.insert(v);
        RAPTOR::UPRAPTOR<0, RAPTOR::NoProfiler> matrix(raptorData, dijkstraGraph, ch, targets, false, true);

        const int departure = clp.value<int>("departure", 8 * 3600);
        const int window = clp.value<int>("window", 0);
        const int samples = std::max(1, clp.value<int>("samples", 1));

        std::ofstream out(clp.value<std::string>("out"));
        out << "from_id,to_id,travel_time_p25,travel_time_p50,travel_time_p75\n";
        for (const Destination& origin : origins) {
            const Vertex source = Vertex(snap(origin.latitude, origin.longitude).first);
            std::vector<std::vector<int>> minutes(destinations.size());
            for (int s = 0; s < samples; ++s) {
                const int dep = departure + (samples > 1 ? s * window / (samples - 1) : 0);
                matrix.run(source, dep);
                for (size_t j = 0; j < destVertex.size(); ++j) {
                    const int arrival = matrix.getEarliestArrivalTime(destVertex[j]);
                    if (arrival < never) minutes[j].push_back((arrival - dep) / 60);
                }
            }
            for (size_t j = 0; j < destinations.size(); ++j) {
                out << origin.name << "," << destinations[j].name << ",";
                if (minutes[j].empty()) {
                    out << ",,\n";  // unreachable → empty percentile cells (NaN)
                } else {
                    out << percentile(minutes[j], 25) << "," << percentile(minutes[j], 50)
                        << "," << percentile(minutes[j], 75) << "\n";
                }
            }
        }
        std::cout << "wrote matrix: " << origins.size() << " origins x "
                  << destinations.size() << " destinations" << std::endl;
        return 0;
    }

    std::vector<Destination> dests;
    if (clp.isSet("dests")) {
        for (const std::string& part : String::split(clp.value<std::string>("dests"), ';')) {
            const std::vector<std::string> nameAndCoord = String::split(part, '@');
            const std::vector<std::string> coord = String::split(nameAndCoord[1], ',');
            dests.push_back({nameAndCoord[0], std::stod(coord[0]), std::stod(coord[1])});
        }
    }

    // Door-to-door needs every vertex queryable; stops-only suffices otherwise.
    IndexedSet<false, Vertex> targets =
        dests.empty() ? IndexedSet<false, Vertex>(ch.numVertices())
                      : IndexedSet<false, Vertex>(Construct::Complete, ch.numVertices());
    if (dests.empty()) {
        for (const StopId stop : raptorData.stops()) targets.insert(stop);
    }

    int source = clp.value<int>("source", 0);
    if (clp.isSet("lat") && clp.isSet("lon")) {
        const auto [vertex, km] = snap(clp.value<double>("lat"), clp.value<double>("lon"));
        source = vertex;
        std::cout << "Origin snapped to vertex " << source << " (" << km << " km away)" << std::endl;
    }
    const int departureTime = clp.value<int>("departure", 8 * 3600);
    const size_t sample = clp.value<size_t>("sample", 25);

    Timer setupTimer;
    RAPTOR::UPRAPTOR<0, RAPTOR::NoProfiler> algorithm(raptorData, dijkstraGraph, ch, targets, false, true);
    const double setupMs = setupTimer.elapsedMilliseconds();

    Timer queryTimer;
    algorithm.run(Vertex(source), departureTime);
    const double queryMs = queryTimer.elapsedMilliseconds();

    const bool sourceIsStop = source < int(raptorData.numberOfStops());
    std::cout << "\nFrom " << (sourceIsStop ? raptorData.stopData[source].name : "vertex " + std::to_string(source))
              << ", departing " << hhmm(departureTime) << ":\n" << std::endl;
    std::cout << "Query: " << queryMs << " ms   (target setup, done once: " << setupMs << " ms)" << std::endl;

    if (!dests.empty()) {
        std::cout << "\nDoor-to-door travel time:" << std::endl;
        for (const Destination& dest : dests) {
            const auto [vertex, km] = snap(dest.latitude, dest.longitude);
            const int arrival = algorithm.getEarliestArrivalTime(Vertex(vertex));
            std::cout << "  ";
            if (arrival >= never) {
                std::cout << "unreachable  " << dest.name;
            } else {
                std::cout << (arrival - departureTime) / 60 << " min\t" << dest.name;
            }
            std::cout << "  (snapped " << int(km * 1000) << " m)" << std::endl;
        }
    }

    std::vector<std::pair<int, StopId>> reached;
    for (const StopId stop : raptorData.stops()) {
        const int arrival = algorithm.getEarliestArrivalTime(Vertex(stop));
        if (arrival >= never) continue;
        reached.emplace_back(arrival - departureTime, stop);
    }
    std::sort(reached.begin(), reached.end());
    if (reached.empty()) return 0;

    std::cout << "\nStops reachable within: ";
    for (const int band : {15, 30, 45, 60}) {
        size_t n = 0;
        for (const auto& r : reached) if (r.first <= band * 60) ++n;
        std::cout << band << "m " << String::prettyInt(n) << "   ";
    }
    std::cout << std::endl;

    for (size_t i = 0; i < std::min(sample, reached.size()); ++i) {
        if (i == 0) std::cout << "\nNearest " << std::min(sample, reached.size()) << " stops:" << std::endl;
        std::cout << "  " << reached[i].first / 60 << " min\t" << raptorData.stopData[reached[i].second].name << std::endl;
    }
    return 0;
}
