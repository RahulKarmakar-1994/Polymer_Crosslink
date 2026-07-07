#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Jul 20 15:48:35 2023

@author: rahul
"""
import numpy
import time
import random
import os
import subprocess
import shutil
import time
start_time = time.time()


def read_lammps_traj(filename):
    natoms = 16000
    i = 0
    f = open(filename , 'r')
    while True:
        s = f.readline().split()
        if not s: break
        if i%(natoms+9) == 0 :
            j = 0
        if j==1:
            time = int(s[0])
        # if j > 8 :
        #     atom_id.append(int(s[0]))
        #     mol_id.append(int(s[1]))
        #     bead_id.append(int(s[2]))
        #     x.append(float(s[3]))
        #     y.append(float(s[4]))
        #     z.append(float(s[5]))
        j = j +1
        i = i +1



    return time

def read_lammps_data_file(filename):
    box_dims_list = []
    # open the file for reading
    with open(filename, 'r') as file:
        lines = file.readlines()
        natoms = int(lines[2].split()[0])
        bonds  = int(lines[4].split()[0])
        Lx = float(lines[7].split()[1])-float(lines[7].split()[0])
        Ly = float(lines[8].split()[1])-float(lines[8].split()[0])
        Lz = float(lines[9].split()[1])-float(lines[9].split()[0])
        box_dims_list.append([Lx,Ly,Lz])
        #found_atoms = False
        #found_bonds = False
        #atom_lines = []
        #bond_lines = []
        #timestep = None
        crosslink_monomer = []

        # iterate over each line in the file
        i = 0
        while i < len(lines):
            timestep = lines[0].split()[11]
            #print(timestep)
            # if "Atoms # molecular" in lines[i]:
            #     #atom_id = []
            #     #mol_id = []
            #     #bead_id = []
            #     #x = []
            #     #y = []
            #     #z = []
            #     for j in range(natoms):
            #         atom_id.append(int(lines[i+j+2].split()[0]))
            #         mol_id.append(int(lines[i+j+2].split()[1]))
            #         bead_id.append(int(lines[i+j+2].split()[2]))
            #         x.append(float(lines[i+j+2].split()[3]))
            #         #x[atom_id[j]-1] = float(lines[i+j+2].split()[3])
            #         y.append(float(lines[i+j+2].split()[4]))
            #         #y[atom_id[j]-1] = float(lines[i+j+2].split()[4])
            #         z.append(float(lines[i+j+2].split()[5]))
            #         #z[atom_id[j]-1] = float(lines[i+j+2].split()[5])
            #         #print(atom_id[j],bead_id[j],x[j],y[j],z[j])

            # if "Bonds" in lines[i]:
            #     #bond_array = np.zeros((bonds,4))
            #     #bond_id = []
            #     #bond_1  = []
            #     #bond_2 = []
            #     for j in range(bonds):
            #         bond_id = int(lines[i+j+2].split()[1])
            #         bond_1 = int(lines[i+j+2].split()[2])
            #         bond_2 = int(lines[i+j+2].split()[3])
            #         if bond_id ==1:
            #             Nbond_id.append(bond_id)
            #             Nbond_1.append(bond_1)
            #             Nbond_2.append(bond_2)
            #         if bond_id ==2 or bond_id ==3:
            #             if bond_1 not in crosslink_monomer:
            #                 crosslink_monomer.append(bond_1)
            #             if bond_2 not in crosslink_monomer:
            #                 crosslink_monomer.append(bond_2)
            #             crosslink_bond_id.append(bond_id)
            #             crosslink_bond1.append(bond_1)
            #             crosslink_bond2.append(bond_2)
            i += 1




    return timestep

start = 0
Total_file_generate = 10000

for i in range(start,Total_file_generate):
    #shutil.copy('in-fene.lammps', str(i+1)+'/in-fene.lammps')
    #change data file content
    if i == 0:
        lammps_file = open("db_in.lammps", "r")
        lammps_content = lammps_file.readlines()
        lammps_content[24] = 'reset_timestep ' + str(i*1000) + '\n'
        lammps_file.close()
        lammps_file_mod = open("db_in.lammps", "w")
        lammps_file_mod.writelines(lammps_content)
        lammps_file_mod.close()
        subprocess.call("./try.sh")
        print('i value is : ', i)
    if i > 0:
        lammps_file = open("db_in.lammps", "r")
        lammps_content = lammps_file.readlines()
        lammps_content[3] = 'read_data       system.data extra/special/per/atom 5000 extra/bond/per/atom 2\n'
        lammps_content[24] = 'reset_timestep ' + str(i*1000) + '\n'
        if (i+1)%100 ==0 :
            lammps_content[54] = 'variable        refile string "restart.data"\n'
            lammps_content[55] = 'restart         1000 ${refile}\n'
        else:
            lammps_content[54] = '#variable        refile string "restart.data"\n'
            lammps_content[55] = '#restart         1000 ${refile}\n'
        if i+1 == 4000:
            lammps_content[41] = 'dump            10 all custom 1000 traj-4000-6000.lammpstrj id mol type x y z ix iy iz\n'
            lammps_content[42] = 'dump_modify     10 sort id append yes\n'
        if i+1 == 6000:
            lammps_content[41] = 'dump            10 all custom 1000 traj-6000-8000.lammpstrj id mol type x y z ix iy iz\n'
            lammps_content[42] = 'dump_modify     10 sort id append yes\n'
        if i+1 == 8000:
            lammps_content[41] = 'dump            10 all custom 1000 traj-8000-10000.lammpstrj id mol type x y z ix iy iz\n'
            lammps_content[42] = 'dump_modify     10 sort id append yes\n'
            lammps_content[66] = 'variable        compLz equal lz\n'
            lammps_content[67] = 'variable        IntPress equal 0.5*lz*(pzz-0.5*(pxx+pyy))\n'
            lammps_content[69] = 'variable        bfile3 string "surface_tension.txt"\n'
            lammps_content[70] = 'fix             st all print 100 " $s  ${IntPress} " append ${bfile3} title '+" '' "+'screen no\n'
        lammps_file.close()
        lammps_file_mod = open("db_in.lammps", "w")
        lammps_file_mod.writelines(lammps_content)
        lammps_file_mod.close()
        system_file = open("system.data", "r")
        list_of_content = system_file.readlines()
        list_of_content[15] = '\n'
        list_of_content[17] = '\n'
        list_of_content[19] = '\n'
        list_of_content[21] = '\n'
        list_of_content[22] = '\n'
        list_of_content[23] = '\n'
        system_file.close()
        system_file_mod = open("system.data", "w")
        system_file_mod.writelines(list_of_content)
        system_file_mod.close()
        subprocess.call("./try.sh")
        print('i value is : ', i)
    # else:  subprocess.call("./try.sh")
    subprocess.run(["python", "MC.py"])
    print('i value is : ', i)
end_time = time.time()
elapsed_time = end_time - start_time

print(f"Elapsed time: {elapsed_time:.6f} seconds")
