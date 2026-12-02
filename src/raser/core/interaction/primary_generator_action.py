'''
Description:  primary_generator_action.py
@Date       : 2025
@Author     : Yuhang Tan, Chenxi Fu (Original: Geant4)
@version    : 2.0
'''

import random

import g4ppyy as g4b

g4b.include("G4VUserPrimaryGeneratorAction.hh")

class GeneralPrimaryGeneratorAction(g4b.G4VUserPrimaryGeneratorAction):
    "My Primary Generator Action"
    def __init__(self,par_in,par_out,par_randx,par_randy,par_type,par_energy,geant4_model,par_num=1):
        super().__init__()
        self.geant4_model=geant4_model
        self.par_num = int(par_num)
        if self.par_num < 1:
            raise ValueError("par_num must be a positive integer")
        self.par_positions = self._particle_vectors(par_in, self.par_num, "par_in")
        out_positions = self._particle_vectors(par_out, self.par_num, "par_out")
        self.par_directions = [
            [out[i] - position[i] for i in range(3)]
            for position, out in zip(self.par_positions, out_positions)
        ]
        self.par_direction = self.par_directions[0]
        particle_table = g4b.G4ParticleTable.GetParticleTable()
        particle = particle_table.FindParticle(par_type) # define particle
        self.particle = particle
        self.par_energies = self._particle_values(par_energy, self.par_num, "par_energy")
        self.par_energy = self.par_energies[0]
        self.position = self.par_positions[0]
        self.randx = par_randx
        self.randy = par_randy

    def GeneratePrimaries(self, event):
        for particle_index in range(self.par_num):
            rdo_x = random.uniform(-self.randx, self.randx)
            rdo_y = random.uniform(-self.randy, self.randy)
            position = self.par_positions[particle_index]
            base_direction = self.par_directions[particle_index]
            direction = g4b.G4ThreeVector(
                base_direction[0] + rdo_x,
                base_direction[1] + rdo_y,
                base_direction[2],
            )
            beam = g4b.G4ParticleGun(1)
            beam.SetParticleEnergy(self.par_energies[particle_index] * g4b.MeV)
            beam.SetParticleMomentumDirection(direction)
            beam.SetParticleDefinition(self.particle)
            beam.SetParticlePosition(
                g4b.G4ThreeVector(
                    position[0] * g4b.um,
                    position[1] * g4b.um,
                    position[2] * g4b.um,
                )
            )
            beam.GeneratePrimaryVertex(event)

    @staticmethod
    def _particle_vectors(value, count, name):
        if not isinstance(value, (list, tuple)) or len(value) < 3:
            raise ValueError(f"{name} must be a 3D vector or a list of 3D vectors")
        if all(isinstance(item, (int, float)) for item in value[:3]):
            vector = [float(item) for item in value[:3]]
            return [vector[:] for _ in range(count)]
        vectors = []
        for item in value:
            if not isinstance(item, (list, tuple)) or len(item) < 3:
                raise ValueError(f"{name} contains a non-3D vector")
            vectors.append([float(component) for component in item[:3]])
        if len(vectors) == 1:
            return [vectors[0][:] for _ in range(count)]
        if len(vectors) != count:
            raise ValueError(f"{name} must contain exactly {count} vectors")
        return vectors

    @staticmethod
    def _particle_values(value, count, name):
        if isinstance(value, (int, float)):
            return [float(value) for _ in range(count)]
        if isinstance(value, (list, tuple)):
            if len(value) == 1:
                return [float(value[0]) for _ in range(count)]
            if len(value) != count:
                raise ValueError(f"{name} must contain exactly {count} values")
            return [float(item) for item in value]
        raise ValueError(f"{name} must be a number or a list of numbers")
        #print("direction:",rdo_x-rdi_x,rdo_y-rdi_y,self.par_direction[2])
        #print(rdi_x,rdi_y,self.position[2])
