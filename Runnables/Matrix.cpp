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

// One-to-many UP-RAPTOR: travel times from one source (a stop id, or -lat/-lon
// snapped to the nearest network vertex) to every stop, plus reachability bands.
int main(int argc, char** argv) {
    CommandLineParser clp(argc, argv);
    pinThreadToCoreId(clp.value<int>("core", 1));
    checkAsserts();

    RAPTOR::Data raptorData(clp.value<std::string>("raptor"));
    raptorData.useImplicitDepartureBufferTimes();
    raptorData.printInfo();
    const TransferGraph dijkstraGraph(clp.value<std::string>("dijkstra"));
    const CH::CH ch(clp.value<std::string>("ch"));

    IndexedSet<false, Vertex> targets(ch.numVertices());
    for (const StopId stop : raptorData.stops()) targets.insert(stop);

    int source = clp.value<int>("source", 0);
    if (clp.isSet("lat") && clp.isSet("lon")) {
        Geometry::Point query;
        query.latitude = clp.value<double>("lat");
        query.longitude = clp.value<double>("lon");
        double best = -1.0;
        for (size_t v = 0; v < dijkstraGraph.numVertices(); ++v) {
            const double d = Geometry::geoDistanceInCM(query, dijkstraGraph[Coordinates][Vertex(v)]);
            if (best < 0.0 || d < best) { best = d; source = int(v); }
        }
        std::cout << "Snapped (" << query.latitude << ", " << query.longitude << ") to nearest vertex "
                  << source << ", " << (best / 100000.0) << " km away" << std::endl;
    }
    const int departureTime = clp.value<int>("departure", 8 * 3600);
    const size_t sample = clp.value<size_t>("sample", 25);

    Timer setupTimer;
    RAPTOR::UPRAPTOR<0, RAPTOR::NoProfiler> algorithm(raptorData, dijkstraGraph, ch, targets, false, true);
    const double setupMs = setupTimer.elapsedMilliseconds();

    Timer queryTimer;
    algorithm.run(Vertex(source), departureTime);
    const double queryMs = queryTimer.elapsedMilliseconds();

    std::vector<std::pair<int, StopId>> reached;
    for (const StopId stop : raptorData.stops()) {
        const int arrival = algorithm.getEarliestArrivalTime(Vertex(stop));
        if (arrival >= never) continue;
        reached.emplace_back(arrival - departureTime, stop);
    }
    std::sort(reached.begin(), reached.end());

    const bool sourceIsStop = source < int(raptorData.numberOfStops());
    std::cout << "\nFrom " << (sourceIsStop ? raptorData.stopData[source].name : "vertex " + std::to_string(source))
              << ", departing " << hhmm(departureTime) << ":\n" << std::endl;
    std::cout << "Query (one-to-all " << String::prettyInt(raptorData.numberOfStops())
              << " stops): " << queryMs << " ms   (target setup, done once: " << setupMs << " ms)" << std::endl;
    std::cout << "Reachable stops:    " << String::prettyInt(reached.size()) << " / "
              << String::prettyInt(raptorData.numberOfStops()) << std::endl;
    if (reached.empty()) return 0;

    std::cout << "Stops reachable within: ";
    for (const int band : {15, 30, 45, 60}) {
        size_t n = 0;
        for (const auto& r : reached) if (r.first <= band * 60) ++n;
        std::cout << band << "m " << String::prettyInt(n) << "   ";
    }
    std::cout << std::endl;

    const auto minutesAt = [&](const double p) {
        return reached[std::min(reached.size() - 1, size_t(p * reached.size()))].first / 60;
    };
    std::cout << "Journey time (min): fastest " << reached.front().first / 60
              << " · median " << minutesAt(0.5) << " · p90 " << minutesAt(0.9)
              << " · slowest " << reached.back().first / 60 << std::endl;

    std::cout << "\nNearest " << std::min(sample, reached.size()) << " stops by public transport:" << std::endl;
    for (size_t i = 0; i < std::min(sample, reached.size()); ++i) {
        std::cout << "  " << reached[i].first / 60 << " min\t" << raptorData.stopData[reached[i].second].name << std::endl;
    }
    return 0;
}
