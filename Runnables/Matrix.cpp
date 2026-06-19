#include <algorithm>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "../DataStructures/Container/IndexedSet.h"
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

    // Nearest network vertex to a coordinate, with the snap distance in km.
    const auto snap = [&](const double lat, const double lon) -> std::pair<int, double> {
        Geometry::Point q;
        q.latitude = lat;
        q.longitude = lon;
        double best = -1.0;
        int vertex = 0;
        for (size_t v = 0; v < dijkstraGraph.numVertices(); ++v) {
            const double d = Geometry::geoDistanceInCM(q, dijkstraGraph[Coordinates][Vertex(v)]);
            if (best < 0.0 || d < best) { best = d; vertex = int(v); }
        }
        return {vertex, best / 100000.0};
    };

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
