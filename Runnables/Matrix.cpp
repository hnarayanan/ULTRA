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

// A points file is one "id,lat,lon" per line, no header.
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

// Linear-interpolated percentile over per-departure travel times (seconds).
inline int percentile(std::vector<int>& xs, const double p) {
    std::sort(xs.begin(), xs.end());
    const double idx = p / 100.0 * (xs.size() - 1);
    const size_t lo = size_t(idx);
    const size_t hi = std::min(lo + 1, xs.size() - 1);
    return int(xs[lo] + (idx - lo) * (xs[hi] - xs[lo]) + 0.5);
}

// One-to-many UP-RAPTOR travel times between coordinate sets, as percentiles
// over departures sampled across a window.
int main(int argc, char** argv) {
    CommandLineParser clp(argc, argv);
    pinThreadToCoreId(clp.value<int>("core", 1));
    checkAsserts();

    RAPTOR::Data raptorData(clp.value<std::string>("raptor"));
    // -noBufferTimes: diagnostic switch, boards with zero interchange buffer.
    if (clp.isSet("noBufferTimes")) {
        for (const StopId stop : raptorData.stops()) raptorData.stopData[stop].minTransferTime = 0;
    }
    raptorData.useImplicitDepartureBufferTimes();
    raptorData.printInfo();
    const TransferGraph dijkstraGraph(clp.value<std::string>("dijkstra"));
    const CH::CH ch(clp.value<std::string>("ch"));

    // Nearest-vertex snapping via a k-d tree over the graph coordinates.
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

        // Restricting the PHAST target graph to the queried destinations.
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
                std::cout << "." << std::endl;  // malformed query: empty field
                continue;
            }
            const Vertex source = Vertex(snap(lat, lon).first);
            std::vector<std::vector<int>> seconds(destinations.size());
            for (int s = 0; s < samples; ++s) {
                const int dep = departure + (samples > 1 ? s * window / (samples - 1) : 0);
                matrix.run(source, dep);
                for (size_t j = 0; j < destVertex.size(); ++j) {
                    const int arrival = matrix.getEarliestArrivalTime(destVertex[j]);
                    if (arrival < never) seconds[j].push_back(arrival - dep);
                }
            }
            for (size_t j = 0; j < destinations.size(); ++j) {
                if (seconds[j].empty()) continue;
                const int p50 = (percentile(seconds[j], 50) + 30) / 60;
                if (p50 <= maxTime) std::cout << destinations[j].name << " " << p50 << "\n";
            }
            std::cout << "." << std::endl;  // end-of-field marker (flushes)
        }
        return 0;
    }

    // Matrix mode: every origin x destination, written as CSV.
    if (clp.isSet("originsFile") && clp.isSet("destsFile")) {
        const std::vector<Destination> origins = readPoints(clp.value<std::string>("originsFile"));
        const std::vector<Destination> destinations = readPoints(clp.value<std::string>("destsFile"));
        std::vector<Vertex> destVertex;
        destVertex.reserve(destinations.size());
        for (const Destination& d : destinations)
            destVertex.push_back(Vertex(snap(d.latitude, d.longitude).first));

        // Restricting the PHAST target graph to the queried destinations.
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
            std::vector<std::vector<int>> seconds(destinations.size());
            for (int s = 0; s < samples; ++s) {
                const int dep = departure + (samples > 1 ? s * window / (samples - 1) : 0);
                matrix.run(source, dep);
                for (size_t j = 0; j < destVertex.size(); ++j) {
                    const int arrival = matrix.getEarliestArrivalTime(destVertex[j]);
                    if (arrival < never) seconds[j].push_back(arrival - dep);
                }
            }
            for (size_t j = 0; j < destinations.size(); ++j) {
                out << origin.name << "," << destinations[j].name << ",";
                if (seconds[j].empty()) {
                    out << ",,\n";  // unreachable: empty percentile cells
                } else {
                    out << (percentile(seconds[j], 25) + 30) / 60 << ","
                        << (percentile(seconds[j], 50) + 30) / 60 << ","
                        << (percentile(seconds[j], 75) + 30) / 60 << "\n";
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

    // Door-to-door needs every vertex queryable; stops-only suffices
    // otherwise, and -journeys / -pairsFile report to the destination's
    // nearest stop so they stay on the light target set.
    const bool journeys = clp.isSet("journeys") || clp.isSet("pairsFile");
    const bool stopsOnly = dests.empty() || journeys;
    IndexedSet<false, Vertex> targets =
        stopsOnly ? IndexedSet<false, Vertex>(ch.numVertices())
                  : IndexedSet<false, Vertex>(Construct::Complete, ch.numVertices());
    if (stopsOnly) {
        for (const StopId stop : raptorData.stops()) targets.insert(stop);
    }

    // A stop-only k-d tree for -journeys destination snapping.
    std::vector<Geometry::Point> stopPoints;
    std::vector<StopId> stopIds;
    for (const StopId stop : raptorData.stops()) {
        stopPoints.push_back(raptorData.stopData[stop].coordinates);
        stopIds.push_back(stop);
    }
    const CoordinateTree<> stopTree(stopPoints);
    const auto snapStop = [&](const double lat, const double lon) -> std::pair<StopId, double> {
        Geometry::Point q;
        q.latitude = lat;
        q.longitude = lon;
        const size_t index = stopTree.getNearestNeighbor(q);
        const double km = Geometry::geoDistanceInCM(q, stopPoints[index]) / 100000.0;
        return {stopIds[index], km};
    };

    const auto printJourney = [&](const RAPTOR::Journey& journey) {
        for (const RAPTOR::JourneyLeg& leg : journey) {
            std::cout << "      " << hhmm(leg.departureTime) << "  ";
            if (leg.usesRoute && leg.routeId != noRouteId) {
                std::cout << raptorData.routeData[leg.routeId].name
                          << "  " << raptorData.stopData[StopId(leg.from)].name
                          << " -> " << raptorData.stopData[StopId(leg.to)].name
                          << "  arr " << hhmm(leg.arrivalTime);
            } else {
                std::cout << "walk " << (leg.arrivalTime - leg.departureTime + 30) / 60 << " min";
                if (size_t(leg.from) < raptorData.numberOfStops()) std::cout << "  from " << raptorData.stopData[StopId(leg.from)].name;
                if (size_t(leg.to) < raptorData.numberOfStops()) std::cout << "  to " << raptorData.stopData[StopId(leg.to)].name;
            }
            std::cout << std::endl;
        }
    };

    int source = clp.value<int>("source", 0);
    if (clp.isSet("lat") && clp.isSet("lon")) {
        const auto [vertex, km] = snap(clp.value<double>("lat"), clp.value<double>("lon"));
        source = vertex;
        std::cout << "Origin snapped to vertex " << source << " (" << km << " km away)" << std::endl;
    }
    const int departureTime = clp.value<int>("departure", 8 * 3600);
    const size_t show = clp.value<size_t>("show", 25);

    Timer setupTimer;
    RAPTOR::UPRAPTOR<0, RAPTOR::NoProfiler> algorithm(raptorData, dijkstraGraph, ch, targets, false, true);
    const double setupMs = setupTimer.elapsedMilliseconds();

    // -pairsFile: "id,olat,olon,dlat,dlon" per line. One target setup,
    // one run per origin; per pair the time and legs to the destination's
    // nearest stop, "PAIR <id>"-headed for machine reading.
    if (clp.isSet("pairsFile")) {
        std::ifstream in(clp.value<std::string>("pairsFile"));
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            const std::vector<std::string> f = String::split(line, ',');
            const auto [ovtx, okm] = snap(std::stod(f[1]), std::stod(f[2]));
            algorithm.run(Vertex(ovtx), departureTime);
            const auto [dstop, dkm] = snapStop(std::stod(f[3]), std::stod(f[4]));
            const int arrival = algorithm.getEarliestArrivalTime(Vertex(dstop));
            std::cout << "PAIR " << f[0] << "  ";
            if (arrival >= never) {
                std::cout << "unreachable";
            } else {
                std::cout << (arrival - departureTime) / 60 << " min";
            }
            std::cout << "  to " << raptorData.stopData[dstop].name
                      << "  (" << int(dkm * 1000) << " m from the point)" << std::endl;
            if (arrival >= never) continue;
            const std::vector<RAPTOR::Journey> options = algorithm.getJourneys(Vertex(dstop));
            if (!options.empty()) printJourney(options.back());
        }
        return 0;
    }

    Timer queryTimer;
    algorithm.run(Vertex(source), departureTime);
    const double queryMs = queryTimer.elapsedMilliseconds();

    const bool sourceIsStop = source < int(raptorData.numberOfStops());
    std::cout << "\nFrom " << (sourceIsStop ? raptorData.stopData[source].name : "vertex " + std::to_string(source))
              << ", departing " << hhmm(departureTime) << ":\n" << std::endl;
    std::cout << "Query: " << queryMs << " ms   (target setup, done once: " << setupMs << " ms)" << std::endl;

    if (!dests.empty()) {
        std::cout << (journeys ? "\nTravel time to the destination's nearest stop:"
                               : "\nDoor-to-door travel time:") << std::endl;
        for (const Destination& dest : dests) {
            Vertex target;
            double km;
            if (journeys) {
                const auto [stop, stopKm] = snapStop(dest.latitude, dest.longitude);
                target = Vertex(stop);
                km = stopKm;
            } else {
                const auto [vertex, vertexKm] = snap(dest.latitude, dest.longitude);
                target = Vertex(vertex);
                km = vertexKm;
            }
            const int arrival = algorithm.getEarliestArrivalTime(target);
            std::cout << "  ";
            if (arrival >= never) {
                std::cout << "unreachable  " << dest.name;
            } else {
                std::cout << (arrival - departureTime) / 60 << " min\t" << dest.name;
            }
            if (journeys) {
                std::cout << "  (to " << raptorData.stopData[StopId(target)].name
                          << ", " << int(km * 1000) << " m from the point)" << std::endl;
            } else {
                std::cout << "  (snapped " << int(km * 1000) << " m)" << std::endl;
            }
            if (!journeys || arrival >= never) continue;
            const std::vector<RAPTOR::Journey> options = algorithm.getJourneys(target);
            if (!options.empty()) printJourney(options.back());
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

    for (size_t i = 0; i < std::min(show, reached.size()); ++i) {
        if (i == 0) std::cout << "\nNearest " << std::min(show, reached.size()) << " stops:" << std::endl;
        std::cout << "  " << reached[i].first / 60 << " min\t" << raptorData.stopData[reached[i].second].name << std::endl;
    }
    return 0;
}
