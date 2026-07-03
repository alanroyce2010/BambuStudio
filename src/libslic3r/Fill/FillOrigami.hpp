#ifndef slic3r_FillOrigami_hpp_
#define slic3r_FillOrigami_hpp_

#include "FillBase.hpp"

namespace Slic3r {

// Origami infill: a flat-foldable Miura crease tessellation traversed as a single
// continuous, crossing-free A-trail (Maekawa => natively Eulerian; Kotzig => the
// A-trail via a spanning tree of the black checkerboard graph). C++ port of
// atrail.py from the origami-toolpath-thesis.
//
// _fill_surface_single generates a Miura over the region's (padded) bounding box,
// traces the A-trail, and clips it to the ExPolygon with intersection_pl. The
// traced stroke is crossing-free by construction; clipping fragments it at the
// part outline (the slicer reconnects the fragments). A later revision can add the
// boundary-tracing clip + parity patch to keep it a single stroke per region.
class FillOrigami : public Fill
{
public:
    ~FillOrigami() override = default;

    // The origami A-trail is crossing-free by construction (Kotzig).
    bool is_self_crossing() override { return false; }

protected:
    Fill* clone() const override { return new FillOrigami(*this); }

    void _fill_surface_single(const FillParams              &params,
                              unsigned int                   thickness_layers,
                              const std::pair<float, Point> &direction,
                              ExPolygon                      expolygon,
                              Polylines                     &polylines_out) override;
};

} // namespace Slic3r

#endif // slic3r_FillOrigami_hpp_
