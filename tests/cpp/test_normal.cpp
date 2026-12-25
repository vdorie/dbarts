// The standard normal and the normal past a bound:
//
// - the tables each is drawn from, against what defines them: the ziggurat's
//   layers have one area and end where the density does, and so do the strips;
// - on scripted uniforms, every layer and every strip: what is taken at once on
//   either side of its edge, and beyond that the comparison with the density,
//   just under it and just over;
// - the normals past the ziggurat's last edge alone, which a run of draws
//   reaches 3 times in 10^4;
// - both draws against the normal distribution function, the second at bounds
//   on either side of every place where its method changes.
//
// Draws come from the suite's own generators, so it neither shifts nor is
// shifted by any other suite's.

#include "assert.hpp"
#include "common.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <iterator>
#include <limits>
#include <vector>

#include <external/nmath.h>
#include <external/normalStrips.h>
#include <external/normalZiggurat.h>
#include <external/random.h>

namespace {

constexpr double kNumPlaces = 0x1p53;
constexpr double kSqrtTwoPi = 2.506628274631000502;

double density(double x) { return std::exp(-0.5 * x * x); }

/// The area under density() past \p x.
double tailArea(double x) {
  return kSqrtTwoPi * ext_pnorm(-x, 0.0, 1.0, 1, 0);
}

bool isClose(double a, double b, double tolerance) {
  return std::fabs(a - b) <= tolerance * std::fabs(b);
}

/// The two uniforms that a draw reads as the 64 bits \p bits.
std::vector<double> uniformsOf(std::uint64_t bits) {
  return {(static_cast<double>(bits >> 32) + 0.5) * 0x1p-32,
          (static_cast<double>(bits & 0xffffffff) + 0.5) * 0x1p-32};
}

/// Those that it reads as \p u, a fine uniform.
std::vector<double> uniformsOfFine(double u) {
  return uniformsOf(static_cast<std::uint64_t>(u * 0x1p52) << 12);
}

/// Those that put the ziggurat's point at \p place in \p layer.
std::vector<double> uniformsOfPlace(std::size_t layer, std::int64_t place) {
  return uniformsOf(static_cast<std::uint64_t>(place) << 10 | layer);
}

double widthOfLayer(std::size_t layer) {
  return zigguratLayers[layer].scale * kNumPlaces;
}

void testZigguratTables() {
  const std::size_t numLayers = std::size(zigguratLayers);
  const double area = widthOfLayer(0) * zigguratHeights[numLayers - 1];
  check(isClose(area,
                zigguratTailStart * density(zigguratTailStart) +
                  tailArea(zigguratTailStart),
                1e-14),
        "normal: the base layer has the area of its rectangle and the tail");
  check(widthOfLayer(numLayers - 1) == zigguratTailStart &&
          zigguratHeights[0] == 1.0,
        "normal: the layers run from the tail's start to the density's top");

  bool sameArea = true, endAtDensity = true, insideDensity = true;
  for (std::size_t i = 0; i < numLayers; ++i) {
    const double width = widthOfLayer(i);
    // up to where the density is the layer's upper edge; the base, up to the
    // tail
    const double under = i == 0   ? zigguratTailStart
                         : i == 1 ? 0.0
                                  : widthOfLayer(i - 1);
    insideDensity =
      insideDensity &&
      std::fabs(static_cast<double>(zigguratLayers[i].numInside) -
                under / width * kNumPlaces) <= 8.0;
    if (i == 0) continue;
    sameArea = sameArea &&
               isClose(width * (zigguratHeights[i - 1] - zigguratHeights[i]),
                       area, 1e-12);
    endAtDensity =
      endAtDensity && isClose(zigguratHeights[i], density(width), 4e-15);
  }
  check(sameArea, "normal: every layer has the base layer's area");
  check(endAtDensity, "normal: every layer ends where the density does");
  check(insideDensity, "normal: what a layer takes at once is under the density");
  printf("ok: the ziggurat's tables\n");
}

void testZigguratLayers() {
  ScriptedUniforms uniforms;
  const auto draw = [&](const std::vector<double>& script) {
    return uniforms.draw(
      [](ext_rng* rng, double) { return ext_rng_simulateStandardNormal(rng); },
      0.0, script);
  };
  bool taken = true, compared = true, accepts = true, refuses = true;
  for (std::size_t i = 0; i < std::size(zigguratLayers); ++i) {
    const std::int64_t numInside = zigguratLayers[i].numInside;
    const std::int64_t last = static_cast<std::int64_t>(kNumPlaces) - 1;
    for (std::int64_t sign : {1, -1}) {
      if (numInside > 0) {
        const std::int64_t place = sign * (numInside - 1);
        const ScriptedDraw inside = draw(uniformsOfPlace(i, place));
        taken = taken && inside.numRead == 2 &&
                inside.value ==
                  static_cast<double>(place) * zigguratLayers[i].scale;
      }
      compared =
        compared && draw(uniformsOfPlace(i, sign * numInside)).numRead > 2;
      if (i == 0) continue;

      // halfway across what the density cuts
      const std::int64_t place = sign * (numInside + (last - numInside) / 2);
      const double x = static_cast<double>(place) * zigguratLayers[i].scale;
      const double share = (density(x) - zigguratHeights[i]) /
                           (zigguratHeights[i - 1] - zigguratHeights[i]);
      std::vector<double> script = uniformsOfPlace(i, place);
      for (double height : {share - 1e-9, share + 1e-9}) {
        const std::vector<double> fine = uniformsOfFine(height);
        script.resize(2);
        script.insert(script.end(), fine.begin(), fine.end());
        const ScriptedDraw cut = draw(script);
        if (height < share)
          accepts = accepts && cut.numRead == 4 && cut.value == x;
        else
          refuses = refuses && cut.numRead > 4;
      }
    }
  }
  check(taken, "normal: a point inside its layer is taken, on either side of 0");
  check(compared, "normal: a point past that is compared with the density");
  check(accepts, "normal: a point just under the density is taken");
  check(refuses, "normal: a point just over the density is drawn again");
  printf("ok: every layer of the ziggurat\n");
}

/// A generator that puts the ziggurat's point in the tail and then gives a
/// Twister's uniforms.
class TailUniforms {
public:
  TailUniforms() {
    ext_rng_userFunction uniform;
    uniform.f.stateful = &next;
    uniform.state = this;
    rng_ = ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uniform);
    source_ = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
    ext_rng_setSeed(source_, 7);
  }
  ~TailUniforms() {
    ext_rng_destroy(rng_);
    ext_rng_destroy(source_);
  }
  TailUniforms(const TailUniforms&) = delete;
  TailUniforms& operator=(const TailUniforms&) = delete;

  double draw(bool negative) {
    const std::int64_t last = static_cast<std::int64_t>(kNumPlaces) - 1;
    script_ = uniformsOfPlace(0, negative ? -last : last);
    numRead_ = 0;
    return ext_rng_simulateStandardNormal(rng_);
  }

private:
  static double next(void* state) {
    TailUniforms& self = *static_cast<TailUniforms*>(state);
    return self.numRead_ < self.script_.size()
             ? self.script_[self.numRead_++]
             : ext_rng_simulateContinuousUniform(self.source_);
  }

  ext_rng* rng_;
  ext_rng* source_;
  std::vector<double> script_;
  std::size_t numRead_ = 0;
};

void testNormalDistribution() {
  TailUniforms tail;
  bool negative = false;
  checkUniform("normal", "past the last edge, either side", [&] {
    negative = !negative;
    const double x = tail.draw(negative);
    return relativeUpperTail(negative ? -x : x, zigguratTailStart);
  });

  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 11);
  checkUniform("normal", "standard", [&] {
    return ext_pnorm(ext_rng_simulateStandardNormal(rng), 0.0, 1.0, 1, 0);
  });
  ext_rng_destroy(rng);
  printf("ok: the standard normal\n");
}

double endOfStrip(std::size_t i) {
  return i + 1 < std::size(normalStrips) ? normalStrips[i + 1].left
                                         : normalStripsEnd;
}

/// The strip's edge nearer 0, where it is as high as the density.
double nearerEdge(std::size_t i) {
  return i < numNormalStripsBelow0 ? endOfStrip(i) : normalStrips[i].left;
}

void testStripTables() {
  const double area = tailArea(normalStripsEnd);
  bool sameArea = true, shapes = true;
  for (std::size_t i = 0; i < std::size(normalStrips); ++i) {
    const NormalStrip& strip = normalStrips[i];
    const double left = strip.left, end = endOfStrip(i), width = end - left;
    sameArea =
      sameArea && isClose(width * density(nearerEdge(i)), area, 1e-12);
    shapes =
      shapes &&
      isClose(strip.ratio, density(left + end - nearerEdge(i)) /
                             density(nearerEdge(i)), 1e-14) &&
      isClose(strip.spread * strip.ratio, width, 1e-12);
  }
  check(normalStrips[numNormalStripsBelow0].left == 0.0 && sameArea,
        "normal: every strip has the area of the tail past them");
  check(shapes, "normal: a strip's ratio and spread are its edges'");

  bool holds = true;
  const std::size_t numCells = std::size(normalStripOfCell);
  const auto startOfCell = [](std::size_t cell) {
    return normalStripsStart +
           static_cast<double>(cell) / normalStripCellsPerUnit;
  };
  for (std::size_t cell = 0; cell < numCells; ++cell) {
    const std::size_t strip = normalStripOfCell[cell];
    holds = holds && normalStrips[strip].left <= startOfCell(cell) &&
            startOfCell(cell) < endOfStrip(strip) &&
            (strip + 1 >= std::size(normalStrips) ||
             startOfCell(cell + 1) <= endOfStrip(strip + 1));
  }
  check(holds && startOfCell(numCells) >= normalStripsEnd,
        "normal: a cell of bounds is in its strip and the next");
  check(normalStripOfCell[0] == 0, "normal: no strip is out of every reach");
  printf("ok: the strips' tables\n");
}

void testStrips() {
  ScriptedUniforms uniforms;
  bool taken = true, compared = true, accepts = true, refuses = true;
  bool past = true;
  // the first strips of the first bound are the only ones below it
  for (double bound : {normalStripsStart, 0.3}) {
    const std::size_t first = normalStripOfCell[static_cast<std::size_t>(
      (bound - normalStripsStart) * normalStripCellsPerUnit)];
    const std::uint64_t numChoices = std::size(normalStrips) + 1 - first;
    const std::uint64_t share =
      std::numeric_limits<std::uint64_t>::max() / numChoices;
    // the uniforms that put the point in strip i at a height over the strip's
    const auto uniformsOfPoint = [&](std::size_t i, double height) {
      const std::uint64_t below = i - first;
      return uniformsOf(below * share + below +
                        static_cast<std::uint64_t>(
                          height * static_cast<double>(share)));
    };
    const auto draw = [&](const std::vector<double>& script) {
      return uniforms.draw(ext_rng_simulateLowerTruncatedStandardNormal, bound,
                           script);
    };

    for (std::size_t i = first; i < std::size(normalStrips); ++i) {
      const NormalStrip& strip = normalStrips[i];
      const double width = endOfStrip(i) - strip.left;
      if (i > first + 1) {
        const double height = strip.ratio - 1e-9;
        const ScriptedDraw under = draw(uniformsOfPoint(i, height));
        taken = taken && under.numRead == 2 &&
                std::fabs(under.value - (strip.left + width)) <= 1e-7 * width;
        // a seventh of the way across
        const double x = strip.left + width / 7.0;
        const double edge = density(x) / density(nearerEdge(i));
        for (double height : {edge - 1e-9, edge + 1e-9}) {
          std::vector<double> script = uniformsOfPoint(i, height);
          const std::vector<double> fine = uniformsOfFine(1.0 / 7.0);
          script.insert(script.end(), fine.begin(), fine.end());
          const ScriptedDraw cut = draw(script);
          if (height < edge)
            accepts = accepts && cut.numRead == 4 &&
                      std::fabs(cut.value - x) <= 1e-12;
          else
            refuses = refuses && cut.numRead > 4;
        }
        compared =
          compared &&
          draw(uniformsOfPoint(i, strip.ratio + 1e-9)).numRead > 2;
      } else {
        // a point of the strip on either side of the bound, under the density
        for (double across : {0.01, 0.25, 0.5, 0.75, 0.99}) {
          std::vector<double> script = uniformsOfPoint(i, 0.5 * strip.ratio);
          const std::vector<double> fine = uniformsOfFine(across);
          script.insert(script.end(), fine.begin(), fine.end());
          const ScriptedDraw near = draw(script);
          past = past && (strip.left + across * width >= bound
                            ? near.numRead == 4
                            : near.numRead > 4) &&
                 near.value >= bound;
        }
      }
    }
  }
  check(taken, "normal past a bound: a point under its strip's is taken");
  check(compared,
        "normal past a bound: a point past that is compared with the density");
  check(accepts, "normal past a bound: a point just under the density is taken");
  check(refuses,
        "normal past a bound: a point just over the density is drawn again");
  check(past, "normal past a bound: no strip gives a draw below the bound");
  printf("ok: every strip\n");
}

void testTruncatedDistribution() {
  ext_rng* rng = ext_rng_create(EXT_RNG_ALGORITHM_MERSENNE_TWISTER, NULL);
  ext_rng_setSeed(rng, 13);
  const double infinity = std::numeric_limits<double>::infinity();
  // the next bound down from each switch, then the switch
  const double stripEdge = normalStrips[numNormalStripsBelow0 + 40].left;
  const double cellEdge = 0.5 + 1.0 / normalStripCellsPerUnit;
  for (double bound :
       {-infinity, -2.5, std::nextafter(normalStripsStart, -infinity),
        normalStripsStart, -1.25, std::nextafter(0.0, -infinity), 0.0,
        std::nextafter(stripEdge, 0.0), stripEdge,
        std::nextafter(cellEdge, 0.0), cellEdge, 1.5, 2.8,
        std::nextafter(normalStripsEnd, 0.0), normalStripsEnd, 6.0}) {
    char what[64];
    std::snprintf(what, sizeof what, "past %.4g", bound);
    bool isPast = true;
    checkUniform("normal", what, [&] {
      const double x = ext_rng_simulateLowerTruncatedStandardNormal(rng, bound);
      isPast = isPast && x >= bound;
      return relativeUpperTail(x, bound);
    });
    check(isPast, "normal past a bound: every draw is past it");
  }
  check(std::isnan(ext_rng_simulateLowerTruncatedStandardNormal(
          rng, std::numeric_limits<double>::quiet_NaN())),
        "normal past a bound: nan at a bound of nan");
  ext_rng_destroy(rng);

  // a generator stuck at 0 puts every point at the left of the first strip
  ext_rng_userFunction uniform;
  uniform.f.stateless = [] { return 0.0; };
  uniform.state = nullptr;
  ext_rng* stuck = ext_rng_create(EXT_RNG_ALGORITHM_USER_UNIFORM, &uniform);
  check(std::isnan(ext_rng_simulateLowerTruncatedStandardNormal(stuck, -1.25)),
        "normal past a bound: nan from a generator that is stuck");
  ext_rng_destroy(stuck);
  printf("ok: the normal past a bound\n");
}

}  // namespace

void runNormalTests() {
  testZigguratTables();
  testZigguratLayers();
  testNormalDistribution();
  testStripTables();
  testStrips();
  testTruncatedDistribution();
}
