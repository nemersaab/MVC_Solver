#pragma once
#include "CSRGraphRep.h"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

// Check the actual original graph before accepting a constructed witness.
// For the two structural routines, MVC_WITNESS optionally saves one-based IDs.
inline bool checkedCover(CSRGraph g, const std::vector<char> &omitted, unsigned cost) {
    if (omitted.size() != g.vertexNum || std::count(omitted.begin(), omitted.end(), 0) != cost)
        return false;
    for (unsigned v = 0; v < g.vertexNum; v++)
        if (omitted[v])
            for (unsigned e = g.srcPtr[v]; e < g.srcPtr[v + 1]; e++)
                if (omitted[g.dst[e]])
                    return false;
    const char *path = std::getenv("MVC_WITNESS");
    if (path && *path) {
        FILE *f = std::fopen(path, "wx");
        if (!f) {
            std::perror("Cannot create new witness");
            return true;
        }
        std::fprintf(f, "s vc %u %u\n", g.vertexNum, cost);
        for (unsigned v = 0; v < g.vertexNum; v++)
            if (!omitted[v])
                std::fprintf(f, "%u\n", v + 1);
        if (std::fclose(f))
            std::perror("Cannot finish witness");
    }
    return true;
}
