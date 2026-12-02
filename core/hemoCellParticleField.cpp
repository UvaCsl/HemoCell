/*
This file is part of the HemoCell library

HemoCell is developed and maintained by the Computational Science Lab 
in the University of Amsterdam. Any questions or remarks regarding this library 
can be sent to: info@hemocell.eu

When using the HemoCell library in scientific work please cite the
corresponding paper: https://doi.org/10.3389/fphys.2017.00563

The HemoCell library is free software: you can redistribute it and/or
modify it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of the
License, or (at your option) any later version.

The library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#include "hemoCellParticleField.h"

#include <algorithm>
#include <cmath>
#include "hemocell.h"
#include "octree.h"
#include "mollerTrumbore.h"
#include "porousMedium.h"
#include "shearRate.h"
#include "tetherLaw.h"
#include "interiorViscosity.h"
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wint-in-bool-context"

using namespace std;
using namespace plb;
#pragma GCC diagnostic pop

namespace hemo {
/* *************** class HemoParticleField3D ********************** */

HemoCellParticleField::HemoCellParticleField(plint nx, plint ny, plint nz)
    : AtomicBlock3D(nx, ny, nz, 0), particleDataTransfer(*(new HemoCellParticleDataTransfer())) {
  boundingBox = Box3D(0, this->getNx() - 1, 0, this->getNy() - 1, 0, this->getNz() - 1);
  dataTransfer = &particleDataTransfer;
  particleDataTransfer.setBlock(*this);
  AddOutputMap();
}

HemoCellParticleField::HemoCellParticleField(HemoCellParticleField const & rhs)
    : AtomicBlock3D(rhs), particleDataTransfer(*(new HemoCellParticleDataTransfer())) {
  boundingBox = Box3D(0, this->getNx() - 1, 0, this->getNy() - 1, 0, this->getNz() - 1);
  delete dataTransfer; // clone made by AtomicBlock3D(rhs); replaced by our own (owned and deleted by AtomicBlock3D)
  dataTransfer = &particleDataTransfer;
  particleDataTransfer.setBlock(*this);
  for (const HemoCellParticle & particle : rhs.particles) { addParticle(particle.sv); }
  ppc_up_to_date = false;
  lpc_up_to_date = false;
  ppt_up_to_date = false;
  pg_up_to_date = false;
  AddOutputMap();
}

HemoCellParticleField::~HemoCellParticleField() {
  // Sanitize for MultiBlockLattice destructor (releasememory). It can't handle releasing non-background dynamics that are not singular
  if (global.enableInteriorViscosity) {
    for (const Dot3D & internalPoint : internalPoints) {
      atomicLattice->get(internalPoint.x, internalPoint.y, internalPoint.z);
      atomicLattice->get(internalPoint.x, internalPoint.y, internalPoint.z)
          .attributeDynamics(&atomicLattice->getBackgroundDynamics());
    }
    InteriorViscosityHelper::get(*cellFields).empty(*this);
  }
}

HemoCellParticleField & HemoCellParticleField::operator=(HemoCellParticleField const & rhs) {
  if (this == &rhs) { return *this; }
  particles.clear();
  lpc_up_to_date = false;
  ppt_up_to_date = false;
  ppc_up_to_date = false;
  preinlet_ppc_up_to_date = false;
  pg_up_to_date = false;
  for (const HemoCellParticle & particle : rhs.particles) { addParticle(particle.sv); }
  return *this;
}

HemoCellParticleField * HemoCellParticleField::clone() const {
  return new HemoCellParticleField(*this);
}

const vector<vector<unsigned int>> & HemoCellParticleField::get_particles_per_type() {
  if (!ppt_up_to_date) { update_ppt(); }
  return _particles_per_type;
}
const map<plint, vector<int>> & HemoCellParticleField::get_particles_per_cell() {
  if (!ppc_up_to_date) { update_ppc(); }
  return _particles_per_cell;
}

const map<plint, bool> & HemoCellParticleField::get_lpc() {
  if (!lpc_up_to_date) { update_lpc(); }
  return _lpc;
}
void HemoCellParticleField::update_lpc() {
  _lpc.clear();
  for (const HemoCellParticle & particle : particles) {
    if (isContainedABS(particle.sv.position, localDomain)) { _lpc[particle.sv.cellId] = true; }
  }
  lpc_up_to_date = true;
}
void HemoCellParticleField::update_ppt() {
  _particles_per_type.clear();
  _particles_per_type.resize(cellFields->size());

  for (unsigned int i = 0; i < particles.size(); i++) { _particles_per_type[particles[i].sv.celltype].push_back(i); }
  ppt_up_to_date = true;
}
void HemoCellParticleField::update_ppc() {
  _particles_per_cell.clear();

  for (unsigned int i = 0; i < particles.size(); i++) { insert_ppc(&particles[i], i); }
  ppc_up_to_date = true;
}

void HemoCellParticleField::update_pg() {
  if (!this->atomicLattice) { return; }
  // One layer of nodes around the lattice block, so that the repulsion of a
  // particle anywhere in the block sees all partners within one node (the
  // block holds particles further out, see deleteNonLocalParticles()).
  particleGrid.build(particles, this->atomicLattice->getLocation(), this->atomicLattice->getNx(),
                     this->atomicLattice->getNy(), this->atomicLattice->getNz(), 1);
  pg_up_to_date = true;
}

void HemoCellParticleField::addParticle(HemoCellParticle * particle) {
  addParticle(particle->sv);
}
void HemoCellParticleField::addParticle(const HemoCellParticle::serializeValues_t & sv) {
  HemoCellParticle *local_sparticle, *particle;
  const hemo::Array<T, 3> & pos = sv.position;
  const map<plint, vector<int>> & particles_per_cell = get_particles_per_cell();

  if (this->isContainedABS(pos, this->getBoundingBox())) {
    //check if we have particle already, if so, we must overwrite but not
    //forget to delete the old entry
    if ((!(particles_per_cell.find(sv.cellId) == particles_per_cell.end()))) {
      if (particles_per_cell.at(sv.cellId)[sv.vertexId] != -1) {
        local_sparticle = &particles[particles_per_cell.at(sv.cellId)[sv.vertexId]];

        //If our particle is local, do not replace it, envelopes are less important
        if (isContainedABS(local_sparticle->sv.position, localDomain)) {
          return;
        } else {
          //We have the particle already, replace it
          local_sparticle->sv = sv;
          particle = local_sparticle;
          particle->setTag(-1);

          //Invalidate lpc hemo::Array
          lpc_up_to_date = false;
          pg_up_to_date = false;
        }
      } else {
        goto outer_else;
      }
    } else {
    outer_else:
      //new entry
      particles.emplace_back(sv);
      particle = &particles.back();

      //invalidate ppt
      ppt_up_to_date = false;
      if (this->isContainedABS(pos, localDomain)) { _lpc[particle->sv.cellId] = true; }
      if (ppc_up_to_date) { //Otherwise its rebuild anyway
        insert_ppc(particle, particles.size() - 1);
      }

      // The particle grid is rebuilt lazily (update_pg) before its next use;
      // every step invalidates it in advanceParticles() anyway, so incremental
      // insertion would not save work.
      pg_up_to_date = false;
    }
  }
}

void HemoCellParticleField::addParticlePreinlet(const HemoCellParticle::serializeValues_t & sv) {
  HemoCellParticle * particle;
  const hemo::Array<T, 3> & pos = sv.position;
  const map<plint, vector<int>> & particles_per_cell = get_particles_per_cell();

  if (this->isContainedABS(pos, this->getBoundingBox())) {
    //check if we have particle already, if so, we must overwrite but not
    //forget to delete the old entry
    if ((!(particles_per_cell.find(sv.cellId) == particles_per_cell.end()))) {
      if (particles_per_cell.at(sv.cellId)[sv.vertexId] != -1) {
        return;
      } else {
        goto outer_else;
      }
    } else {
    outer_else:
      //new entry
      particles.emplace_back(sv);
      particle = &particles.back();

      //invalidate ppt
      ppt_up_to_date = false;
      if (this->isContainedABS(pos, localDomain)) { _lpc[particle->sv.cellId] = true; }
      if (ppc_up_to_date) { //Otherwise its rebuild anyway
        insert_ppc(particle, particles.size() - 1);
      }

      pg_up_to_date = false; // rebuilt lazily, see addParticle()
    }
  }
}

void inline HemoCellParticleField::insert_ppc(HemoCellParticle * sparticle, unsigned int index) {
  if (_particles_per_cell.find(sparticle->sv.cellId) == _particles_per_cell.end()) {
    _particles_per_cell[sparticle->sv.cellId].resize((*cellFields)[sparticle->sv.celltype]->numVertex, -1);
  }
  _particles_per_cell.at(sparticle->sv.cellId)[sparticle->sv.vertexId] = index;
}
void inline HemoCellParticleField::insert_preinlet_ppc(HemoCellParticle * sparticle, unsigned int index) {
  if (_preinlet_particles_per_cell.find(sparticle->sv.cellId) == _preinlet_particles_per_cell.end()) {
    _preinlet_particles_per_cell[sparticle->sv.cellId].resize((*cellFields)[sparticle->sv.celltype]->numVertex);
    for (unsigned int i = 0; i < _preinlet_particles_per_cell[sparticle->sv.cellId].size(); i++) {
      _preinlet_particles_per_cell[sparticle->sv.cellId][i] = -1;
    }
  }
  _preinlet_particles_per_cell.at(sparticle->sv.cellId)[sparticle->sv.vertexId] = index;
}

void HemoCellParticleField::removeParticles(plint tag) {
  //Almost the same, but we save a lot of branching by making a seperate function

  const unsigned int old_size = particles.size();
  for (unsigned int i = 0; i < particles.size(); i++) {
    if (particles[i].getTag() == tag) {
      particles[i] = std::move(particles.back());
      particles.pop_back();
      i--;
    }
  }
  if (particles.size() != old_size) {
    lpc_up_to_date = false;
    ppt_up_to_date = false;
    ppc_up_to_date = false;
    pg_up_to_date = false;
  }
}

void HemoCellParticleField::removeParticles(plb::Box3D domain, plint tag) {
  //Almost the same, but we save a lot of branching by making a seperate function
  Box3D finalDomain;

  intersect(domain, this->getBoundingBox(), finalDomain);

  const unsigned int old_size = particles.size();
  for (unsigned int i = 0; i < particles.size(); i++) {
    if (particles[i].getTag() == tag && this->isContainedABS(particles[i].sv.position, finalDomain)) {
      particles[i] = std::move(particles.back());
      particles.pop_back();
      i--;
    }
  }
  if (particles.size() != old_size) {
    lpc_up_to_date = false;
    ppt_up_to_date = false;
    ppc_up_to_date = false;
    pg_up_to_date = false;
  }
}

void HemoCellParticleField::removeParticles(plb::Box3D domain) {
  //Almost the same, but we save a lot of branching by making a seperate function

  Box3D finalDomain;

  intersect(domain, this->getBoundingBox(), finalDomain);

  const unsigned int old_size = particles.size();
  for (unsigned int i = 0; i < particles.size(); i++) {
    if (this->isContainedABS(particles[i].sv.position, finalDomain)) {
      particles[i] = std::move(particles.back());
      particles.pop_back();
      i--;
    }
  }
  if (particles.size() != old_size) {
    lpc_up_to_date = false;
    ppt_up_to_date = false;
    ppc_up_to_date = false;
    pg_up_to_date = false;
  }
}

//remove everything outside this domain
void HemoCellParticleField::removeParticles_inverse(Box3D domain) {
  //Almost the same, but we save a lot of branching by making a seperate function

  Box3D finalDomain;

  intersect(domain, this->getBoundingBox(), finalDomain);

  const unsigned int old_size = particles.size();
  for (unsigned int i = 0; i < particles.size(); i++) {
    if (!this->isContainedABS(particles[i].sv.position, finalDomain)) {
      particles[i] = std::move(particles.back());
      particles.pop_back();
      i--;
    }
  }
  if (particles.size() != old_size) {
    lpc_up_to_date = false;
    ppt_up_to_date = false;
    ppc_up_to_date = false;
    pg_up_to_date = false;
  }
}

void HemoCellParticleField::findParticles(plb::Box3D domain, std::vector<HemoCellParticle *> & found) {
  found.clear();
  PLB_ASSERT(contained(domain, this->getBoundingBox()));
  for (HemoCellParticle & particle : particles) {
    if (this->isContainedABS(particle.sv.position, domain)) { found.push_back(&particle); }
  }
}

void HemoCellParticleField::findParticles(plb::Box3D domain, std::vector<const HemoCellParticle *> & found) const {
  found.clear();
  PLB_ASSERT(contained(domain, this->getBoundingBox()));
  for (const HemoCellParticle & particle : particles) {
    if (this->isContainedABS(particle.sv.position, domain)) { found.push_back(&particle); }
  }
}
void HemoCellParticleField::findParticles(plb::Box3D domain, std::vector<HemoCellParticle *> & found, pluint type) {
  found.clear();
  PLB_ASSERT(contained(domain, this->getBoundingBox()));
  //hemo::Array<T,3> pos;
  const vector<vector<unsigned int>> & particles_per_type = get_particles_per_type();
  if (!(particles_per_type.size() > type)) {
    return;
  } else {
    for (const unsigned int i : particles_per_type[type]) {
      if (this->isContainedABS(particles[i].sv.position, domain)) { found.push_back(&(particles[i])); }
    }
  }
}

inline plint HemoCellParticleField::nearestCell(T const pos) const {
  return nearestNode(pos);
}

inline void HemoCellParticleField::computeGridPosition(hemo::Array<T, 3> const & position, plint * iX, plint * iY,
                                                       plint * iZ) const {
  Dot3D const & location = this->getLocation();
  *iX = nearestCell(position[0]) - location.x;
  *iY = nearestCell(position[1]) - location.y;
  *iZ = nearestCell(position[2]) - location.z;
}

void HemoCellParticleField::computeGridPosition(hemo::Array<T, 3> const & position, plint & iX, plint & iY,
                                                plint & iZ) const {
  Dot3D const & location = this->getLocation();
  iX = nearestCell(position[0]) - location.x;
  iY = nearestCell(position[1]) - location.y;
  iZ = nearestCell(position[2]) - location.z;
}

void HemoCellParticleField::issueWarning(HemoCellParticle & p) {
  cout
      << "(HemoCell) (Delete Cells) WARNING! Particle deleted from local domain. This means the whole cell will be deleted!"
      << endl;
  cout << "\t Particle ID:" << p.sv.cellId << endl;
  cout << "\t Position: " << p.sv.position[0] << ", " << p.sv.position[1] << ", " << p.sv.position[2]
       << "; vel.: " << p.sv.v[0] << ", " << p.sv.v[1] << ", " << p.sv.v[2] << "; force: " << p.sv.force[0] << ", "
       << p.sv.force[1] << ", " << p.sv.force[2] << endl;
}

int HemoCellParticleField::deleteIncompleteCells(pluint ctype, bool verbose) {
  return deleteIncompleteCellsImpl(true, ctype, nullptr, verbose);
}

int HemoCellParticleField::deleteIncompleteCells(const bool verbose) {
  return deleteIncompleteCellsImpl(false, 0, nullptr, verbose);
}

int HemoCellParticleField::deleteBrokenCells(const plint envelope, const bool verbose) {
  const Box3D near = localDomain.enlarge(envelope);
  return deleteIncompleteCellsImpl(false, 0, &near, verbose);
}

void HemoCellParticleField::snapshotParticles() {
  // The originals are moved aside unchanged (the vector buffer is swapped, so
  // their addresses, and the force pointers aliasing them, stay valid).
  particlesSnapshot.swap(particles);
  particles = particlesSnapshot;
  lpc_up_to_date = false;
  ppt_up_to_date = false;
  ppc_up_to_date = false;
  preinlet_ppc_up_to_date = false;
  pg_up_to_date = false;
}

void HemoCellParticleField::restoreParticles() {
  particles.swap(particlesSnapshot);
  vector<HemoCellParticle>().swap(particlesSnapshot); // release the copy
  lpc_up_to_date = false;
  ppt_up_to_date = false;
  ppc_up_to_date = false;
  preinlet_ppc_up_to_date = false;
  pg_up_to_date = false;
}

int HemoCellParticleField::deleteIncompleteCellsImpl(const bool onlyType, const pluint ctype, const Box3D * near,
                                                     const bool verbose) {
  int deleted = 0;
  const map<plint, vector<int>> & particles_per_cell = get_particles_per_cell();
  //Warning, TODO, high complexity, should be rewritten
  //For now abuse tagging and the remove function
  for (const auto & lpc_it : particles_per_cell) {
    const vector<int> & cell = lpc_it.second;
    bool broken = false;
    int present = -1; // index of any particle of this cell that is present
    for (pluint i = 0; i < cell.size(); i++) {
      if (cell[i] == -1) {
        broken = true;
      } else if (present < 0) {
        present = cell[i];
      }
      if (broken && present >= 0) { break; }
    }
    if (!broken || present < 0) { continue; }
    if (onlyType && particles[present].sv.celltype != ctype) { continue; }
    if (near) {
      bool isNear = false;
      for (const int index : cell) {
        if (index >= 0 && isContainedABS(particles[index].sv.position, *near)) {
          isNear = true;
          break;
        }
      }
      if (!isNear) { continue; }
    }

    bool warningIssued = false;
    for (pluint i = 0; i < cell.size(); i++) {
      if (cell[i] == -1) { continue; }

      //issue warning
      if (verbose) {
        if (!warningIssued) {
          if (isContainedABS(particles[cell[i]].sv.position, localDomain)) {
            issueWarning(particles[cell[i]]);
            warningIssued = true;
          }
        }
      }

      //actually add to tobedeleted list
      particles[cell[i]].setTag(1);
      deleted++;
    }
  }

  //We have our list, now abuse the removeall function
  if (deleted > 0) { removeParticles(1); }

  return deleted;
}

void HemoCellParticleField::setlocalDomain(Box3D & localDomain_) {
  localDomain = localDomain_;
  localDomain.x0 -= this->getLocation().x;
  localDomain.x1 -= this->getLocation().x;
  localDomain.y0 -= this->getLocation().y;
  localDomain.y1 -= this->getLocation().y;
  localDomain.z0 -= this->getLocation().z;
  localDomain.z1 -= this->getLocation().z;
}


void HemoCellParticleField::advanceParticles() {
  plb::Box3D const box = atomicLattice->getBoundingBox();
  plb::Dot3D const location = atomicLattice->getLocation();
  bool anyOnBoundary = false;
  for (HemoCellParticle & particle : particles) {
    particle.advance();
    //By lack of better place, check if it is on a boundary, if so, delete it
    const plint x = nearestNode(particle.sv.position[0] - location.x);
    const plint y = nearestNode(particle.sv.position[1] - location.y);
    const plint z = nearestNode(particle.sv.position[2] - location.z);

    if ((x >= box.x0) && (x <= box.x1) && (y >= box.y0) && (y <= box.y1) && (z >= box.z0) && (z <= box.z1)) {
      if (atomicLattice->get(x, y, z).getDynamics().isBoundary()) {
        particle.tag = 1;
        anyOnBoundary = true;
      }
    }
  }
  // Tag 1 is only set above at this point (other users remove their tagged
  // particles immediately), so the removal pass can be skipped if none hit a wall.
  if (anyOnBoundary) { removeParticles(1); }

  lpc_up_to_date = false;
  pg_up_to_date = false;
}

void HemoCellParticleField::separateForceVectors() {
  // Save the total force as it will be applied in the next iteration. It is
  // deliberately *not* recomputed here: recomputing the constitutive model at
  // output time would change sv.force for cell types with a material timescale
  // separation and thereby make the trajectory depend on the output interval.
  for (HemoCellParticle & sparticle : particles) {
    //Save Total Force
    sparticle.force_total = sparticle.sv.force + sparticle.sv.force_repulsion;

    //Just repoint all possible outputs for now //TODO only repoint the ones we
    //want

    sparticle.force_volume = new hemo::Array<T, 3>({0.0, 0.0, 0.0});
    allocated_for_output.push_back(sparticle.force_volume);
    sparticle.force_link = new hemo::Array<T, 3>({0.0, 0.0, 0.0});
    allocated_for_output.push_back(sparticle.force_link);
    sparticle.force_area = new hemo::Array<T, 3>({0.0, 0.0, 0.0});
    allocated_for_output.push_back(sparticle.force_area);
    sparticle.force_bending = new hemo::Array<T, 3>({0.0, 0.0, 0.0});
    allocated_for_output.push_back(sparticle.force_bending);
    sparticle.force_visc = new hemo::Array<T, 3>({0.0, 0.0, 0.0});
    allocated_for_output.push_back(sparticle.force_visc);
    sparticle.force_inner_link = new hemo::Array<T, 3>({0.0, 0.0, 0.0});
    allocated_for_output.push_back(sparticle.force_inner_link);
  }
}

void HemoCellParticleField::updateResidenceTime(unsigned int rtime) {
  for (HemoCellParticle & sparticle : particles) { sparticle.sv.restime += rtime; }
}


void HemoCellParticleField::unifyForceVectors() {
  for (const hemo::Array<T, 3> * mem : allocated_for_output) { delete mem; }
  allocated_for_output.clear();
  for (HemoCellParticle & sparticle : particles) { sparticle.repoint_force_vectors(); }
}

void HemoCellParticleField::applyConstitutiveModel(bool forced) {
  map<plint, vector<HemoCellParticle *>> * ppc_new = new map<plint, vector<HemoCellParticle *>>();
  const map<plint, vector<int>> & particles_per_cell = get_particles_per_cell();
  map<plint, bool> lpc;
  //Fill it here, probably needs optimization, ah well ...
  for (const auto & pair : particles_per_cell) {
    const plint cid = pair.first;
    const vector<int> & cell = pair.second;
    (*ppc_new)[cid].resize(cell.size());
    for (unsigned int i = 0; i < cell.size(); i++) {
      if (cell[i] == -1) {
        (*ppc_new).erase(cid); //not complete, remove entry
        goto no_add_lpc;
      } else {
        (*ppc_new)[cid][i] = &particles[cell[i]];
      }
    }
    lpc[cid] = true;
  no_add_lpc:;
  }

  for (pluint ctype = 0; ctype < (*cellFields).size(); ctype++) {
    if ((*cellFields).hemocell.iter % (*cellFields)[ctype]->timescale == 0 || forced) {
      vector<HemoCellParticle *> found;
      findParticles(getBoundingBox(), found, ctype);
      if (found.size() > 0) {
        //only reset forces when the forces actually point at it. During output
        //they point to separate arrays (separateForceVectors) and sv.force must
        //keep the force that is spread in the next iteration.
        if (found[0]->force_area == &found[0]->sv.force) {
          for (HemoCellParticle * particle : found) {
            particle->sv.force = {0., 0., 0.};
#ifdef INTERIOR_VISCOSITY
            particle->normalDirection = {0., 0., 0.};
#endif
          }
        }
      }
      (*cellFields)[ctype]->mechanics->ParticleMechanics(*ppc_new, lpc, ctype);
    }
  }

  delete ppc_new;
}

void HemoCellParticleField::applyRepulsionForce(bool forced) {
  const T r_const = cellFields->repulsionConstant;
  const T r_cutoff = cellFields->repulsionCutoff;
  if (!pg_up_to_date) { update_pg(); }
  for (HemoCellParticle & particle : particles) { particle.sv.force_repulsion = {0., 0., 0.}; }
  computePairRepulsion(particles, particleGrid, r_const, r_cutoff);
}

void HemoCellParticleField::capRepulsionForce(const T limit) {
  for (HemoCellParticle & particle : particles) {
    hemo::Array<T, 3> & force = particle.sv.force_repulsion;
    const T magnitude = sqrt(force[0] * force[0] + force[1] * force[1] + force[2] * force[2]);
    if (magnitude > limit) { force *= limit / magnitude; }
  }
}

#ifdef INTERIOR_VISCOSITY
void HemoCellParticleField::internalGridPointsMembrane(Box3D domain) {
  // This could be done less complex I guess?
  for (const HemoCellParticle & particle : particles) { // Go over each particle
    if (!(*cellFields)[particle.sv.celltype]->doInteriorViscosity) { continue; }

    for (unsigned int i = 0; i < particle.kernelCoordinates.size(); i++) {
      const hemo::Array<T, 3> latPos =
          particle.kernelCoordinates[i] - (particle.sv.position - atomicLattice->getLocation());
      const hemo::Array<T, 3> & normalP = particle.normalDirection;

      if (computeLength(latPos) > (*cellFields)[particle.sv.celltype]->mechanics->cellConstants.edge_mean_eq) {
        continue;
      }

      T dot1 = hemo::dot(latPos, normalP);

      if (dot1 < 0.) { // Node is inside
        InteriorViscosityHelper::get(*cellFields)
            .add(*this,
                 {particle.kernelCoordinates[i][0], particle.kernelCoordinates[i][1], particle.kernelCoordinates[i][2]},
                 (*cellFields)[particle.sv.celltype]->interiorViscosityTau);
        particle.kernelLocations[i]->attributeDynamics((*cellFields)[particle.sv.celltype]->innerViscosityDynamics);
      } else { // Node is outside
        InteriorViscosityHelper::get(*cellFields)
            .remove(*this, {particle.kernelCoordinates[i][0], particle.kernelCoordinates[i][1],
                            particle.kernelCoordinates[i][2]});
        particle.kernelLocations[i]->attributeDynamics(&atomicLattice->getBackgroundDynamics());
      }
    }
  }
}

// For performance reason, this is only executed once every n iterations to make
// sure that there are no higher viscosity grid points left after substantial movement
void HemoCellParticleField::findInternalParticleGridPoints(Box3D domain) {
  // Reset all the lattice points to the orignal relaxation parameter
  for (const Dot3D & internalPoint : internalPoints) {
    atomicLattice->get(internalPoint.x, internalPoint.y, internalPoint.z);
    atomicLattice->get(internalPoint.x, internalPoint.y, internalPoint.z)
        .attributeDynamics(&atomicLattice->getBackgroundDynamics());
  }
  InteriorViscosityHelper::get(*cellFields).empty(*this);

  for (const auto & pair : get_lpc()) { // Go over each cell?
    const plint cid = pair.first;
    const vector<int> & cell = get_particles_per_cell().at(cid);
    const pluint ctype = particles[cell[0]].sv.celltype;

    // Plt and Wbc now have normal tau internal, so we don't have
    // to raycast these particles
    if (!(*cellFields)[ctype]->doInteriorViscosity) { continue; }

    hemo::OctreeStructCell octCell(3, 1, 30, (*cellFields)[ctype]->mechanics->cellConstants.triangle_list, particles,
                                   cell);

    std::set<Array<plint, 3>> innerNodes;
    octCell.findInnerNodes(atomicLattice, particles, cell, innerNodes);
    for (const Array<plint, 3> & node : innerNodes) {
      InteriorViscosityHelper::get(*cellFields)
          .add(*this, {node[0], node[1], node[2]}, (*cellFields)[ctype]->interiorViscosityTau);
      atomicLattice->get(node[0], node[1], node[2]).attributeDynamics((*cellFields)[ctype]->innerViscosityDynamics);
    }
  }
}
#else
void HemoCellParticleField::findInternalParticleGridPoints(Box3D domain) {
  fatal("findInternalParticleGridPoints() needs a library built with INTERIOR_VISCOSITY.");
}
void HemoCellParticleField::internalGridPointsMembrane(Box3D domain) {
  fatal("internalGridPointsMembrane() needs a library built with INTERIOR_VISCOSITY.");
}
#endif

void HemoCellParticleField::interpolateFluidVelocity(Box3D domain) {
  // Preallocating
  hemo::Array<T, 3> velocity;
  plb::Array<T, 3> velocity_comp;

  for (HemoCellParticle & particle : particles) {
    // Only particles owned by this block: interpolation is always followed by
    // syncEnvelopes(), which drops the envelope copies and receives them again
    // with the velocity their owner interpolated.
    if (!isContainedABS(particle.sv.position, localDomain)) { continue; }

    // We have the kernels (computed in spreadParticleForce()), now calculate
    // the velocity of the particle.
    velocity = {0.0, 0.0, 0.0};
    for (pluint j = 0; j < particle.kernelLocations.size(); j++) {
      // Direct access
      particle.kernelLocations[j]->computeVelocity(velocity_comp);
      velocity += (velocity_comp * particle.kernelWeights[j]);
    }
    particle.sv.v = velocity;
  }
}

void HemoCellParticleField::spreadParticleForce(Box3D domain) {
#ifndef INTERIOR_VISCOSITY
  // Envelope copies more than two nodes outside the bulk only reach envelope
  // nodes from the second layer on. Those forces are never used: Palabos
  // collides the bulk plus the active fluid envelope, which HemoCell keeps at
  // one layer (initializeCellfield()), envelope populations are overwritten by
  // communication, and interpolation and output read at most the first
  // envelope layer. So their kernels and spreading are skipped. (Interior
  // viscosity uses the kernels of all particles, so it keeps computing them.)
  const plb::Box3D spreadDomain = localDomain.enlarge(2);
#endif
  // A non-finite force (e.g. from a degenerate triangle of a broken cell)
  // would make the whole lattice NaN; such a vertex spreads nothing and is
  // removed, which deletes its cell like any incomplete cell.
  plint nonFinite = 0;
  for (HemoCellParticle & particle : particles) {
    const T force_mag = norm(particle.sv.force);
#ifdef FORCE_LIMIT
    // Capping force to ensure stability -> NOTE: this can introduce an error if forces are large!
    // !(a <= b) is also true for NaN, so the finiteness check costs nothing
    // for forces within the limit.
    if (!(force_mag <= param::f_limit)) {
      if (std::isfinite(force_mag)) {
        particle.sv.force *= param::f_limit / force_mag;
      } else {
        dropNonFiniteParticle(particle, nonFinite);
        continue;
      }
    }
#else
    if (!std::isfinite(force_mag)) {
      dropNonFiniteParticle(particle, nonFinite);
      continue;
    }
#endif

#ifndef INTERIOR_VISCOSITY
    if (!isContainedABS(particle.sv.position, spreadDomain)) {
      particle.kernelLocations.clear();
      particle.kernelWeights.clear();
      continue;
    }
#endif

    //Trick to allow for different kernels for different particle types.
    (*cellFields)[particle.sv.celltype]->kernelMethod(*atomicLattice, particle);

    // Directly change the force on a node, quick-and-dirty solution.
    const T force[3] = {particle.sv.force_repulsion[0] + particle.sv.force[0],
                        particle.sv.force_repulsion[1] + particle.sv.force[1],
                        particle.sv.force_repulsion[2] + particle.sv.force[2]};
    for (pluint j = 0; j < particle.kernelLocations.size(); j++) {
      // Direct access
      T * const external = particle.kernelLocations[j]->external.data;
      const T weight = particle.kernelWeights[j];
      external[0] += force[0] * weight;
      external[1] += force[1] * weight;
      external[2] += force[2] * weight;
    }
  }
  if (nonFinite > 0) { removeParticles(1); }
}

void HemoCellParticleField::dropNonFiniteParticle(HemoCellParticle & particle, plint & count) {
  if (count == 0) {
    warning("Non-finite force on vertex ", particle.sv.vertexId, " of cell ",
            cellFields->base_cell_id(particle.sv.cellId), " (type ", (*cellFields)[particle.sv.celltype]->name,
            ") at (", particle.sv.position[0], ", ", particle.sv.position[1], ", ", particle.sv.position[2],
            "); its cell is removed.");
  }
  count++;
  particle.sv.force = {0., 0., 0.};
  particle.kernelLocations.clear();
  particle.kernelWeights.clear();
  particle.setTag(1);
}

void HemoCellParticleField::populateBoundaryParticles(const ScalarField3D<int> & repelling) {
  // The nodes that repel (walls and dense porous nodes, HemoCellFields::populateBoundaryParticles())
  // next to nodes that do not, from one layer beyond the lattice block on
  // each side, so that every particle of the block sees every repelling node
  // within one node of it.
  boundaryParticles.clear();
  const Dot3D lattice = atomicLattice->getLocation(), flags = repelling.getLocation();
  // Offset of the flag field's local coordinates from the lattice's.
  const plint ox = lattice.x - flags.x, oy = lattice.y - flags.y, oz = lattice.z - flags.z;
  const plint nx = atomicLattice->getNx(), ny = atomicLattice->getNy(), nz = atomicLattice->getNz();
  if (ox < 2 || oy < 2 || oz < 2 || repelling.getNx() < nx + ox + 2 || repelling.getNy() < ny + oy + 2 ||
      repelling.getNz() < nz + oz + 2) {
    fatal("(Repulsion) The repelling-node field does not reach two layers around the lattice block.");
  }
  auto repels = [&repelling, ox, oy, oz](plint x, plint y, plint z) {
    return repelling.get(x + ox, y + oy, z + oz) != 0;
  };
  for (plint x = -1; x <= nx; x++) {
    for (plint y = -1; y <= ny; y++) {
      for (plint z = -1; z <= nz; z++) {
        if (!repels(x, y, z)) { continue; }
        bool nextToFree = false;
        for (plint xx = x - 1; xx <= x + 1 && !nextToFree; xx++) {
          for (plint yy = y - 1; yy <= y + 1 && !nextToFree; yy++) {
            for (plint zz = z - 1; zz <= z + 1 && !nextToFree; zz++) { nextToFree = !repels(xx, yy, zz); }
          }
        }
        if (nextToFree) { boundaryParticles.push_back(Dot3D(x, y, z)); }
      }
    }
  }
}

void HemoCellParticleField::applyBoundaryRepulsionForce(bool resetFirst) {
  if (!pg_up_to_date) { update_pg(); }
  if (resetFirst) {
    for (HemoCellParticle & particle : particles) { particle.sv.force_repulsion = {0., 0., 0.}; }
  }
  const T & br_cutoff = cellFields->boundaryRepulsionCutoff;
  const T & br_const = cellFields->boundaryRepulsionConstant;
  // The grid covers the lattice block and its margin.
  const plint m = particleGrid.getMargin();
  const plint x1 = particleGrid.getNx() + m - 1, y1 = particleGrid.getNy() + m - 1, z1 = particleGrid.getNz() + m - 1;
  for (Dot3D & b_particle : boundaryParticles) {
    for (plint x = b_particle.x - 1; x <= b_particle.x + 1; x++) {
      if (x < -m || x > x1) { continue; }
      for (plint y = b_particle.y - 1; y <= b_particle.y + 1; y++) {
        if (y < -m || y > y1) { continue; }
        for (plint z = b_particle.z - 1; z <= b_particle.z + 1; z++) {
          if (z < -m || z > z1) { continue; }
          const unsigned int index = particleGrid.index(x, y, z);
          const unsigned int * const index_end = particleGrid.end(index);
          for (const unsigned int * i = particleGrid.begin(index); i != index_end; ++i) {
            HemoCellParticle & lParticle = particles[*i];
            const hemo::Array<T, 3> dv = lParticle.sv.position - (b_particle + this->atomicLattice->getLocation());
            const T distance = sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
            if (distance < br_cutoff && distance > 0) { // see repulseParticlePair()
              const hemo::Array<T, 3> rfm = br_const * (1 / (distance / br_cutoff)) * (dv / distance);
              lParticle.sv.force_repulsion = lParticle.sv.force_repulsion + rfm;
            }
          }
        }
      }
    }
  }
}

plint HemoCellParticleField::flagBindingParticles(PorousMedium & porous, plint radius) {
  const std::vector<Dot3D> & nodes = porous.bindingNodeList(atomicBlockId);
  if (nodes.empty()) { return 0; }
  plint flagged = 0;
  if (!pg_up_to_date) { update_pg(); }
  const Dot3D location = atomicLattice->getLocation();
  const plint nx = atomicLattice->getNx(), ny = atomicLattice->getNy(), nz = atomicLattice->getNz();
  for (const Dot3D & node : nodes) {
    const hemo::Array<T, 3> at = {T(node.x + location.x), T(node.y + location.y), T(node.z + location.z)};
    for (plint x = std::max(plint(0), node.x - radius); x <= std::min(nx - 1, node.x + radius); x++) {
      for (plint y = std::max(plint(0), node.y - radius); y <= std::min(ny - 1, node.y + radius); y++) {
        for (plint z = std::max(plint(0), node.z - radius); z <= std::min(nz - 1, node.z + radius); z++) {
          const unsigned int index = particleGrid.index(x, y, z);
          const unsigned int * const end = particleGrid.end(index);
          for (const unsigned int * i = particleGrid.begin(index); i != end; ++i) {
            HemoCellParticle & particle = particles[*i];
            if (particle.sv.solidify) { continue; }
            const HemoCellField & type = *(*cellFields)[particle.sv.celltype];
            if (!type.doSolidifyMechanics || type.binding.mode != HemoCellField::Binding::Direct) { continue; }
            // Owners decide; syncEnvelopes() takes the flag to the copies.
            if (!isContainedABS(particle.sv.position, localDomain)) { continue; }
            const hemo::Array<T, 3> d = particle.sv.position - at;
            if (d[0] * d[0] + d[1] * d[1] + d[2] * d[2] > type.binding.distance * type.binding.distance) { continue; }
            // (x, y, z) is the particle's nearest node (the grid bins by it).
            const T shear = shearRate(atomicLattice->get(x, y, z));
            if (shear < type.binding.shearMin || shear > type.binding.shearMax) { continue; }
            particle.sv.solidify = true;
            flagged++;
          }
        }
      }
    }
  }
  return flagged;
}

void HemoCellParticleField::depositBoundCells(PorousMedium & porous, std::vector<plint> & boundPerType,
                                              double & volume) {
  const std::map<plint, std::vector<int>> & cells = get_particles_per_cell();
  const Dot3D location = atomicLattice->getLocation();
  // The lattice bulk of this block, absolute: every node is deposited by its owner only.
  SmartBulk3D bulk(cellFields->hemocell.domain_lattice->getMultiBlockManagement(), atomicBlockId);
  const Box3D owned = bulk.getBulk();
  auto isOwned = [&owned](const Dot3D & node) {
    return node.x >= owned.x0 && node.x <= owned.x1 && node.y >= owned.y0 && node.y <= owned.y1 && node.z >= owned.z0 &&
           node.z <= owned.z1;
  };
  const T nodeVolume = param::dx * param::dx * param::dx;
  std::vector<Dot3D> nodes;
  bool removed = false;
  for (const auto & pair : cells) {
    const std::vector<int> & cell = pair.second;
    bool flagged = false, complete = true;
    int first = -1;
    for (int i : cell) {
      if (i < 0) {
        complete = false;
        continue;
      }
      if (first < 0) { first = i; }
      flagged = flagged || particles[i].sv.solidify;
    }
    if (!flagged) { continue; }
    const pluint ctype = particles[first].sv.celltype;
    if (complete) {
      // The same nodes and centroid on every block that holds the complete cell.
      HemoCellField & type = *(*cellFields)[ctype];
      type.mechanics->bindingMechanics(cell, particles, nodes);
      hemo::Array<T, 3> centroid = {0., 0., 0.};
      for (int i : cell) { centroid += particles[i].sv.position; }
      centroid /= T(cell.size());
      const Dot3D centre(nearestNode(centroid[0]), nearestNode(centroid[1]), nearestNode(centroid[2]));
      if (nodes.empty()) { nodes.push_back(centre); } // a thin cell that encloses no node
      for (const Dot3D & node : nodes) {
        if (!isOwned(node)) { continue; }
        volume +=
            nodeVolume * porous.addSolidFraction(type.binding.component, atomicBlockId, node.x - location.x,
                                                 node.y - location.y, node.z - location.z, type.binding.solidFraction);
      }
      if (isOwned(centre)) { boundPerType[ctype]++; }
    }
    // Every block removes every particle of the cell it holds, complete or not.
    for (int i : cell) {
      if (i >= 0) {
        particles[i].setTag(1);
        removed = true;
      }
    }
  }
  if (removed) { removeParticles(1); }
}

void HemoCellParticleField::rebuildAnchorNodes(const ScalarField3D<int> & flags,
                                               const std::vector<Dot3D> & bindingNodes) {
  anchorNodes.clear();
  const plint nx = atomicLattice->getNx(), ny = atomicLattice->getNy(), nz = atomicLattice->getNz();
  // Envelope nodes beyond a non-periodic side of the domain are no fluid.
  const MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *cellFields->hemocell.domain_lattice;
  const Box3D domain = lattice.getBoundingBox();
  const Dot3D location = atomicLattice->getLocation();
  const plint low[3] = {lattice.periodicity().get(0) ? -nx : domain.x0 - location.x,
                        lattice.periodicity().get(1) ? -ny : domain.y0 - location.y,
                        lattice.periodicity().get(2) ? -nz : domain.z0 - location.z};
  const plint high[3] = {lattice.periodicity().get(0) ? 2 * nx : domain.x1 - location.x,
                         lattice.periodicity().get(1) ? 2 * ny : domain.y1 - location.y,
                         lattice.periodicity().get(2) ? 2 * nz : domain.z1 - location.z};
  static const int faces[6][3] = {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}};
  for (const Dot3D & node : bindingNodes) {
    for (const int * face : faces) {
      const Dot3D next(node.x + face[0], node.y + face[1], node.z + face[2]);
      if (next.x < 0 || next.y < 0 || next.z < 0 || next.x >= nx || next.y >= ny || next.z >= nz) { continue; }
      if (next.x < low[0] || next.y < low[1] || next.z < low[2] || next.x > high[0] || next.y > high[1] ||
          next.z > high[2]) {
        continue;
      }
      if (flags.get(next.x, next.y, next.z)) { continue; }
      if (atomicLattice->get(next.x, next.y, next.z).getDynamics().isBoundary()) { continue; }
      anchorNodes.push_back(next);
    }
  }
  std::sort(anchorNodes.begin(), anchorNodes.end());
  anchorNodes.erase(std::unique(anchorNodes.begin(), anchorNodes.end()), anchorNodes.end());
  anchorShearRates.assign(anchorNodes.size(), 0);
}

void HemoCellParticleField::refreshAnchorShearRates() {
  if (!cellFields->tetherShearWindow) { return; }
  for (size_t a = 0; a < anchorNodes.size(); a++) {
    const Dot3D & node = anchorNodes[a];
    anchorShearRates[a] = shearRate(atomicLattice->get(node.x, node.y, node.z));
  }
}

void HemoCellParticleField::applyAdhesionForce() {
  if (anchorNodes.empty()) { return; }
  if (!pg_up_to_date) { update_pg(); }
  refreshAnchorShearRates();
  const Dot3D location = atomicLattice->getLocation();
  const plint nx = atomicLattice->getNx(), ny = atomicLattice->getNy(), nz = atomicLattice->getNz();
  frictionWeights.assign(particles.size(), 0);
  for (size_t a = 0; a < anchorNodes.size(); a++) {
    const Dot3D & anchor = anchorNodes[a];
    const T shear = anchorShearRates[a];
    const hemo::Array<T, 3> at = {T(anchor.x + location.x), T(anchor.y + location.y), T(anchor.z + location.z)};
    // The range is at most one lattice spacing: the 3 x 3 x 3 nodes around the anchor.
    for (plint x = std::max(plint(0), anchor.x - 1); x <= std::min(nx - 1, anchor.x + 1); x++) {
      for (plint y = std::max(plint(0), anchor.y - 1); y <= std::min(ny - 1, anchor.y + 1); y++) {
        for (plint z = std::max(plint(0), anchor.z - 1); z <= std::min(nz - 1, anchor.z + 1); z++) {
          const unsigned int index = particleGrid.index(x, y, z);
          const unsigned int * const end = particleGrid.end(index);
          for (const unsigned int * i = particleGrid.begin(index); i != end; ++i) {
            HemoCellParticle & particle = particles[*i];
            const HemoCellField & type = *(*cellFields)[particle.sv.celltype];
            if (!type.tethers()) { continue; }
            const HemoCellField::Binding & b = type.binding;
            if (shear < b.tetherShearMin || shear > b.tetherShearMax) { continue; }
            const T weight = addTetherAttraction(at - particle.sv.position, b.tetherForce, b.tetherRange,
                                                 particle.sv.force_repulsion);
            if (weight > frictionWeights[*i]) { frictionWeights[*i] = weight; }
          }
        }
      }
    }
  }
  // Friction against the motion relative to the (resting) binding surface,
  // with the vertex velocity of the last velocity update.
  for (size_t i = 0; i < particles.size(); i++) {
    if (frictionWeights[i] <= 0) { continue; }
    HemoCellParticle & particle = particles[i];
    const T gamma = (*cellFields)[particle.sv.celltype]->binding.tetherFriction;
    if (gamma > 0) { particle.sv.force_repulsion -= (gamma * frictionWeights[i]) * particle.sv.v; }
  }
}

void HemoCellParticleField::markTetheredVertices() {
  // Only owners decide; syncEnvelopes() takes the marks to the copies.
  for (HemoCellParticle & particle : particles) {
    if ((*cellFields)[particle.sv.celltype]->tethers() && isContainedABS(particle.sv.position, localDomain)) {
      particle.sv.tethered = false;
    }
  }
  if (anchorNodes.empty()) { return; }
  if (!pg_up_to_date) { update_pg(); }
  refreshAnchorShearRates();
  const Dot3D location = atomicLattice->getLocation();
  const plint nx = atomicLattice->getNx(), ny = atomicLattice->getNy(), nz = atomicLattice->getNz();
  for (size_t a = 0; a < anchorNodes.size(); a++) {
    const Dot3D & anchor = anchorNodes[a];
    const T shear = anchorShearRates[a];
    const hemo::Array<T, 3> at = {T(anchor.x + location.x), T(anchor.y + location.y), T(anchor.z + location.z)};
    for (plint x = std::max(plint(0), anchor.x - 1); x <= std::min(nx - 1, anchor.x + 1); x++) {
      for (plint y = std::max(plint(0), anchor.y - 1); y <= std::min(ny - 1, anchor.y + 1); y++) {
        for (plint z = std::max(plint(0), anchor.z - 1); z <= std::min(nz - 1, anchor.z + 1); z++) {
          const unsigned int index = particleGrid.index(x, y, z);
          const unsigned int * const end = particleGrid.end(index);
          for (const unsigned int * i = particleGrid.begin(index); i != end; ++i) {
            HemoCellParticle & particle = particles[*i];
            if (particle.sv.tethered) { continue; }
            const HemoCellField & type = *(*cellFields)[particle.sv.celltype];
            if (!type.tethers()) { continue; }
            const HemoCellField::Binding & b = type.binding;
            if (shear < b.tetherShearMin || shear > b.tetherShearMax) { continue; }
            if (!isContainedABS(particle.sv.position, localDomain)) { continue; }
            const hemo::Array<T, 3> d = at - particle.sv.position;
            if (d[0] * d[0] + d[1] * d[1] + d[2] * d[2] < b.tetherRange * b.tetherRange) {
              particle.sv.tethered = true;
            }
          }
        }
      }
    }
  }
}

plint HemoCellParticleField::arrestTetheredCells(std::vector<plint> & tetheredPerType) {
  plint flagged = 0;
  for (const auto & pair : get_particles_per_cell()) {
    const std::vector<int> & cell = pair.second;
    if (std::find(cell.begin(), cell.end(), -1) != cell.end()) { continue; } // complete cells only
    HemoCellParticle & first = particles[cell[0]];
    const HemoCellField & type = *(*cellFields)[first.sv.celltype];
    if (!type.tethers()) { continue; }
    const HemoCellField::Binding & b = type.binding;
    // In vertex-ID order: the same on every block that holds the cell.
    plint tethered = 0;
    hemo::Array<T, 3> v = {0., 0., 0.};
    for (int i : cell) {
      tethered += particles[i].sv.tethered ? 1 : 0;
      v += particles[i].sv.v;
    }
    v /= T(cell.size());
    const bool held = tethered >= b.minTetheredVertices;
    const bool slow = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) < b.arrestSpeed;
    const uint16_t count = !(held && slow)                     ? 0
                           : first.sv.arrestCount < UINT16_MAX ? uint16_t(first.sv.arrestCount + 1)
                                                               : uint16_t(UINT16_MAX);
    const bool arrested = count >= b.arrestSteps;
    for (int i : cell) {
      HemoCellParticle & particle = particles[i];
      if (!isContainedABS(particle.sv.position, localDomain)) { continue; }
      particle.sv.arrestCount = count;
      if (arrested) {
        particle.sv.solidify = true;
        flagged++;
      }
    }
    if (held && isContainedABS(first.sv.position, localDomain)) { tetheredPerType[type.ctype]++; }
  }
  return flagged;
}

HemoCellParticleDataTransfer & HemoCellParticleField::getDataTransfer() {
  return particleDataTransfer;
}
HemoCellParticleDataTransfer const & HemoCellParticleField::getDataTransfer() const {
  return particleDataTransfer;
}

std::string HemoCellParticleField::getBlockName() {
  return std::string("HemoParticleField3D");
}

HemoCellFields * HemoCellParticleField::cellFields = 0;
}
