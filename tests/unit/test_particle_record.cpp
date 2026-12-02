#include "gtest/gtest.h"

#include "hemoCellParticle.h"

#include <cstddef>
#include <cstdint>
#include <cstring>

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

// Transient binding (plan, D11): the arrest counter and the tethered mark
// fit into the padding as well, after the members the record had before.
TEST(ParticleRecord, ArrestCounterFitsIntoPadding) {
  typedef hemo::HemoCellParticle::serializeValues_t Record;
  EXPECT_EQ(sizeof(Record), sizeof(RecordWithoutFlags));
  EXPECT_GT(offsetof(Record, arrestCount), offsetof(Record, solidify));
  EXPECT_GT(offsetof(Record, tethered), offsetof(Record, arrestCount));
  EXPECT_LE(offsetof(Record, tethered) + sizeof(bool), sizeof(RecordWithoutFlags));
}

TEST(ParticleRecord, NewParticlesAreNotFlagged) {
  hemo::HemoCellParticle particle(hemo::Array<T, 3>({1., 2., 3.}), 5, 7, 0);
  EXPECT_FALSE(particle.sv.solidify);
  EXPECT_EQ(particle.sv.arrestCount, 0);
  EXPECT_FALSE(particle.sv.tethered);
}

// A record of a checkpoint written before transient binding: its padding is
// zero (the constructor clears it), so it reads as counter 0, not tethered.
TEST(ParticleRecord, OlderRecordsReadAsNotTethered) {
  hemo::HemoCellParticle older(hemo::Array<T, 3>({1., 2., 3.}), 5, 7, 0);
  RecordWithoutFlags bytes;
  std::memset(static_cast<void *>(&bytes), 0, sizeof(bytes));
  bytes.position = older.sv.position;
  bytes.cellId = older.sv.cellId;
  bytes.vertexId = older.sv.vertexId;
  bytes.celltype = older.sv.celltype;
  hemo::HemoCellParticle::serializeValues_t record;
  std::memcpy(static_cast<void *>(&record), &bytes, sizeof(record));
  hemo::HemoCellParticle loaded(record);
  EXPECT_EQ(loaded.sv.arrestCount, 0);
  EXPECT_FALSE(loaded.sv.tethered);
  EXPECT_EQ(loaded.sv.cellId, 5);
  EXPECT_EQ(loaded.sv.vertexId, 7);
}
