#include "SequentialParameterized.h"
#include "Sequential.h"

void SequentialParameterized(CSRGraph graph, unsigned k, unsigned* kFound) {
    if (k >= graph.vertexNum) {
        graph.del();
        *kFound = 1;
        return;
    }
    *kFound = sequentialCover(graph, k + 1, k) <= k;
}
