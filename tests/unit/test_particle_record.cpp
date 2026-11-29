#include "gtest/gtest.h"

#include "hemoCellParticle.h"

#include <cstddef>
#include <cstdint>

// The particle record (serializeValues_t) is transferred and checkpointed as
// raw bytes. Flags added to it must fit into its padding, so that its size
// and with it the MPI messages and checkpoint layout stay as they were.

namespace {

// The record without the solidify flag, which used to be compiled in only
// with SOLIDIFY_MECHANICS.
struct RecordWithoutFlags {
  hemo::Array<T, 3> v;
  hemo::Array<T, 3> position;
  hemo::Array<T, 3> force;
  hemo::Array<T, 3> force_repulsion;
#if HEMOCELL_MATERIAL_INTEGRATION == 2
  hemo::Array<T, 3> vPrevious;
#endif
  plint cellId;
  uint16_t vertexId;
  unsigned int restime;
  unsigned char celltype;
};

} // namespace

TEST(ParticleRecord, SolidifyFlagFitsIntoPadding) {
  typedef hemo::HemoCellParticle::serializeValues_t Record;
  EXPECT_EQ(sizeof(Record), sizeof(RecordWithoutFlags));
  EXPECT_GE(offsetof(Record, solidify), offsetof(RecordWithoutFlags, celltype) + 1);
}

TEST(ParticleRecord, NewParticlesAreNotFlagged) {
  hemo::HemoCellParticle particle(hemo::Array<T, 3>({1., 2., 3.}), 5, 7, 0);
  EXPECT_FALSE(particle.sv.solidify);
}
