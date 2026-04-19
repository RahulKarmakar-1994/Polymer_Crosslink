#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug 15 16:27:46 2023

@author: rahul
"""

import numpy as np
import math
import random
import time
import subprocess
#seed_value = 44  # You can use any integer value as the seed
#random.seed(seed_value)

start_time = time.time()



def build_verlet_list2(x,y,z, box_size, cutoff,chain_length): #verlet neighbour list with 1st method
    verlet_list = [[] for _ in range(N_tot)]
    distance_list = [[] for _ in range(N_tot)]
    for i in range(N_tot-1):
        if (i+1) % chain_length ==0:
            for j in range(i + 1, N_tot):
                xdis = x[i] - x[j]
                xdis = xdis - box_size[0][0]*round(xdis/box_size[0][0])
                ydis = y[i] - y[j]
                ydis = ydis - box_size[0][1]*round(ydis/box_size[0][1])
                zdis = z[i] - z[j]
                zdis = zdis - box_size[0][2]*round(zdis/box_size[0][2])
                distance = math.sqrt(xdis*xdis+ydis*ydis+zdis*zdis)
                if distance < cutoff:
                    #verlet_list[atom_id[i]-1].append(atom_id[j]-1)
                    #verlet_list[atom_id[j]-1].append(atom_id[i]-1)
                    verlet_list[i].append(j)
                    verlet_list[j].append(i)
                    distance_list[i].append(distance)
                    distance_list[j].append(distance)
        else:
            for j in range(i + 2, N_tot):
                xdis = x[i] - x[j]
                xdis = xdis - box_size[0][0]*round(xdis/box_size[0][0])
                ydis = y[i] - y[j]
                ydis = ydis - box_size[0][1]*round(ydis/box_size[0][1])
                zdis = z[i] - z[j]
                zdis = zdis - box_size[0][2]*round(zdis/box_size[0][2])
                distance = math.sqrt(xdis*xdis+ydis*ydis+zdis*zdis)
                if distance < cutoff:
                    #verlet_list[atom_id[i]-1].append(atom_id[j]-1)
                    #verlet_list[atom_id[j]-1].append(atom_id[i]-1)
                    verlet_list[i].append(j)
                    verlet_list[j].append(i)
                    distance_list[i].append(distance)
                    distance_list[j].append(distance)
                
    return verlet_list , distance_list

def build_verlet_list(x,y,z, box_size, cutoff,chain_length): #verlet neighbour list with 2nd method
    verlet_list = [[] for _ in range(N_tot)]
    distance_list = [[] for _ in range(N_tot)]
    for i in range(N_tot-1):
        if atom_id[i] % chain_length == 0:
            for j in range(i + 1, N_tot):
                if atom_id[j] != atom_id[i]-1:
                    xdis = x[i] - x[j]
                    xdis = xdis - box_size[0][0]*round(xdis/box_size[0][0])
                    ydis = y[i] - y[j]
                    ydis = ydis - box_size[0][1]*round(ydis/box_size[0][1])
                    zdis = z[i] - z[j]
                    zdis = zdis - box_size[0][2]*round(zdis/box_size[0][2])
                    distance = math.sqrt(xdis*xdis+ydis*ydis+zdis*zdis)
                    if distance < cutoff:
                        #verlet_list[atom_id[i]-1].append(atom_id[j]-1)
                        #verlet_list[atom_id[j]-1].append(atom_id[i]-1)
                        verlet_list[i].append(j)
                        verlet_list[j].append(i)
                        distance_list[i].append(distance)
                        distance_list[j].append(distance)
                #else: print(atom_id[j], atom_id[i])        
        else:
            for j in range(i + 1, N_tot):
                if atom_id[j] != atom_id[i]-1 and atom_id[j] != atom_id[i]+1:
                    xdis = x[i] - x[j]
                    xdis = xdis - box_size[0][0]*round(xdis/box_size[0][0])
                    ydis = y[i] - y[j]
                    ydis = ydis - box_size[0][1]*round(ydis/box_size[0][1])
                    zdis = z[i] - z[j]
                    zdis = zdis - box_size[0][2]*round(zdis/box_size[0][2])
                    distance = math.sqrt(xdis*xdis+ydis*ydis+zdis*zdis)
                    if distance < cutoff:
                        #verlet_list[atom_id[i]-1].append(atom_id[j]-1)
                        #verlet_list[atom_id[j]-1].append(atom_id[i]-1)
                        verlet_list[i].append(j)
                        verlet_list[j].append(i)
                        distance_list[i].append(distance)
                        distance_list[j].append(distance) 
                #else: print(atom_id[j], atom_id[i])        
    return verlet_list , distance_list

def read_pair_distance(filename,verlet_list_test,distance_list_test):
    i = 0
    fpair = open(filename , 'r')
    while True:
        s = fpair.readline().split()
        if not s : break
        if i == 3:
            entry = int(s[0])
            break
        i = i + 1
    #print(entry)  
    fpair.close()
    fpair = open(filename , 'r') 
    i = 0
    while True:
        s = fpair.readline().split()
        if not s : break
        if i%(entry+9) == 0 :
            j = 0
        if j==1:
            time = int(s[0])      
        if j > 8:
            atom1 = int(s[1])
            atom2 = int(s[2])
            dis12 = float(s[3])
            if dis12 < cutoff:
                verlet_list_test[atom1-1].append(atom2-1)
                verlet_list_test[atom2-1].append(atom1-1)
                distance_list_test[atom1-1].append(dis12)
                distance_list_test[atom2-1].append(dis12)
        j = j + 1
        i = i + 1
    return time,entry,verlet_list_test,distance_list_test


def read_lammps_traj(filename,natoms):
    i = 0
    f = open(filename , 'r')
    while True:
        s = f.readline().split()
        if not s: break
        if i%(natoms+9) == 0 :
            j = 0
        if j==1:
            time = int(s[0])     
        if j > 8 :
            atom_id.append(int(s[0]))
            mol_id.append(int(s[1]))
            bead_id.append(int(s[2]))
            x.append(float(s[3]))
            y.append(float(s[4]))
            z.append(float(s[5]))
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
            if "Atoms # full" in lines[i]:
                #atom_id = []
                #mol_id = []
                #bead_id = []
                #x = []
                #y = []
                #z = []
                for j in range(natoms):
                    atom_id1.append(int(lines[i+j+2].split()[0]))
                    mol_id1.append(int(lines[i+j+2].split()[1]))
                    bead_id1.append(int(lines[i+j+2].split()[2]))
                    #x1.append(float(lines[i+j+2].split()[3]))
                    x1[atom_id1[j]-1] = float(lines[i+j+2].split()[4])
                    ix1[atom_id1[j]-1] = int(lines[i+j+2].split()[7])
                    #y1.append(float(lines[i+j+2].split()[4]))
                    y1[atom_id1[j]-1] = float(lines[i+j+2].split()[5])
                    iy1[atom_id1[j]-1] = int(lines[i+j+2].split()[8])
                    #z1.append(float(lines[i+j+2].split()[5]))
                    z1[atom_id1[j]-1] = float(lines[i+j+2].split()[6])
                    iz1[atom_id1[j]-1] = int(lines[i+j+2].split()[9])
                    #print(atom_id[j],bead_id[j],x[j],y[j],z[j])
                    
            if "Bonds" in lines[i]:  
                #bond_array = np.zeros((bonds,4))
                #bond_id = []
                #bond_1  = []
                #bond_2 = []
                for j in range(bonds):
                    bond_id = int(lines[i+j+2].split()[1])
                    bond_1 = int(lines[i+j+2].split()[2])
                    bond_2 = int(lines[i+j+2].split()[3])
                    if bond_id ==1:
                        Nbond_id.append(bond_id)
                        Nbond_1.append(bond_1)
                        Nbond_2.append(bond_2)
                    if bond_id ==2 or bond_id ==3:    
                        if bond_1 not in crosslink_monomer: 
                            crosslink_monomer.append(bond_1)
                        if bond_2 not in crosslink_monomer: 
                            crosslink_monomer.append(bond_2)
                        crosslink_bond_id.append(bond_id)
                        crosslink_bond1.append(bond_1)    
                        crosslink_bond2.append(bond_2)    
            i += 1
        
    
    
    
    return timestep, natoms,bonds, box_dims_list, crosslink_monomer 

crosslink_bead_type = [2]
N_tot = 10000
atom_id1 = []
mol_id1 = []
bead_id1 = []
atom_id = []
mol_id = []
bead_id = []
x = []
y = []
z = []
x1 = np.zeros(N_tot)
y1 = np.zeros(N_tot)
z1 = np.zeros(N_tot)
ix1 = np.zeros(N_tot,dtype=int)
iy1 = np.zeros(N_tot,dtype=int)
iz1 = np.zeros(N_tot,dtype=int)
Nbond_id = []
Nbond_1  = []
Nbond_2 = []
crosslink_bond_id = []
crosslink_bond1 = []
crosslink_bond2 = []
filea = "system.data"

#time_aa_ab_bb, count2_aa_ab_bb, count3_aa_ab_bb = read_lammps_data_file(file)
time_aa_ab_bb, N_tot,Nbonds,box_dims_list, crosslink_monomer = read_lammps_data_file(filea)

#atom_id.sort()  # Sort the list in descending order
U_bond = len(Nbond_id)

M = N_tot - len(crosslink_monomer) # Number of pbond forming beads

Nb = len(crosslink_monomer)/2  # Number of total crosslink bonds, Here this is constant


fileb ="traj-current.lammpstrj"
#Form neibourlist for each atom

time_aa_ab_bb = read_lammps_traj(fileb,N_tot)

Reactive_beads =  [atom_id[i] for i in range(len(bead_id)) if bead_id[i] in crosslink_bead_type]
chain_length = int(N_tot/(N_tot-U_bond))
print('Current Reactive beads' , len(Reactive_beads))
print('Current_timestep: ' , time_aa_ab_bb)
print('Total Number of atoms:', N_tot)
print('Total normal bonds: ' ,U_bond)
print('Chain length in no crosslink state is:', chain_length)
print('Number of crosslink bonds:', Nb)
cutoff = 1.49   
#verlet_list1, distance_list1 = build_verlet_list2(x,y,z, box_dims_list, cutoff,chain_length)



# Compile the C++ program (if needed)
# subprocess.run(['g++', 'neighbourlist.cpp', '-o', 'neighbourlist'])




# result = subprocess.run(
#     ['./neighbourlist', str(N_tot), str(U_bond),str(cutoff)],
#     capture_output=True,
#     text=True
# )

# # Parse the captured output and convert it into a 2D Python list
# # captured_output = result.stdout.strip()  # Remove leading/trailing whitespace
# # lines = captured_output.split('\n')
# # dynamic_2d_list = [list(map(int, line.split())) for line in lines]

# # # Print the captured dynamic 2D list
# # for row in dynamic_2d_list:
# #     print(row)
    
    
    
# Parse the captured output and extract the two dynamic 2D lists
# captured_output = result.stdout.strip()
# lists = captured_output.split("List2:")
# list1_output, list2_output = lists[0], lists[1]

# # Parse list1 output and convert it into a 2D Python list
# list1_lines = list1_output.strip().split('\n')
# verlet_list = [list(map(int, line.split())) for line in list1_lines]

# # Parse list2 output and convert it into a 2D Python list
# list2_lines = list2_output.strip().split('\n')
# distance_list = [list(map(float, line.split())) for line in list2_lines]

# if verlet_list[0][0] == 0:
#     verlet_list[0] = []
#     distance_list[0] = []

# del list1_lines
# del list2_lines
# del list1_output
# del list2_output

# file_neighbourlist = open('neighbourlist.txt' , 'r')
# verlet_list = [[] for _ in range(N_tot)]
# i = 0
# while True:
#     line = file_neighbourlist.readline()
#     s = line.split()
#     # if not s.split: 
#     for j in range(len(s)):
#         verlet_list[i].append(int(s[j]))
#     if not line: break    
#     i += 1    

# file_distancelist = open('distancelist.txt' , 'r')
# distance_list = [[] for _ in range(N_tot)]
# i = 0
# while True:
#     line = file_distancelist.readline()
#     s = line.split()
#     # if not s.split: 
#     for j in range(len(s)):
#         distance_list[i].append(float(s[j]))
#     if not line: break    
#     i += 1    


verlet_list = [[] for _ in range(N_tot)]
distance_list = [[] for _ in range(N_tot)]
filepairdis = "pairdistance.dump"            

time_pair_file,entry,verlet_list, distance_list= read_pair_distance(filepairdis,verlet_list,distance_list)

print('Current_timestep in pair file: ' , time_pair_file)
print('Total entry in pair file: ' , entry)

# Incorporation of crosslinked monomer in the neighbourlist as they were not present in the list of pair distance
for i in range(len(crosslink_bond1)):
    pair1 = crosslink_bond1[i]
    pair2 = crosslink_bond2[i]
    verlet_list[pair1-1].append(pair2-1)
    verlet_list[pair2-1].append(pair1-1)
    xdis = x[pair1-1] - x[pair2-1]
    xdis = xdis - box_dims_list[0][0]*round(xdis/box_dims_list[0][0])
    ydis = y[pair1-1] - y[pair2-1]
    ydis = ydis - box_dims_list[0][1]*round(ydis/box_dims_list[0][1])
    zdis = z[pair1-1] - z[pair2-1]
    zdis = zdis - box_dims_list[0][2]*round(zdis/box_dims_list[0][2])
    bondeddis = math.sqrt(xdis*xdis+ydis*ydis+zdis*zdis)
    assert(bondeddis < cutoff)
    distance_list[pair1-1].append(bondeddis)
    distance_list[pair2-1].append(bondeddis)

# test_atom = 9279
# for i in range(3103,3104):
#     xdis = x[i] - x[test_atom]
#     xdis = xdis - box_dims_list[0][0]*round(xdis/box_dims_list[0][0])
#     ydis = y[i] - y[test_atom]
#     ydis = ydis - box_dims_list[0][1]*round(ydis/box_dims_list[0][1])
#     zdis = z[i] - z[test_atom]
#     zdis = zdis - box_dims_list[0][2]*round(zdis/box_dims_list[0][2])
#     dis = math.sqrt(xdis*xdis+ydis*ydis+zdis*zdis)
#     print(dis,atom_id[i],atom_id[test_atom],x[test_atom],xdis,y[test_atom],ydis,z[test_atom],zdis)

#%%
#if verlet_list1 == verlet_list :
#    print("Both lists are equal.")
#else:
#    print("Lists are not equal.")


#if distance_list1 == distance_list :
#    print("Both lists are equal.")
#else:
#    print("Lists are not equal.")
#%%
with open("MCoutput.txt", 'a+') as file:
            file.writelines(["##----------------------------##"])
            file.close()
with open("MCoutput.txt", 'a+') as file:
            file.writelines(["timestep = %s\n" % (str(time_aa_ab_bb))])
            file.close()
#start MC
MCstep = 200
Pf = Pr = 0.5
mu = 20.0 # This is the dynamic bond chemical potential, It will dictate the crosslink percentage

T = 1
K = 30.0
Rc = 1.5
sigma = 1.0
eps = 1.0
def FENE(r,K,Rc,eps,T):
    #print(r)
    U = -0.5*K*Rc*Rc*math.log(1-(r/Rc)*(r/Rc)) + 4*eps*((sigma/r)**12-(sigma/r)**6) + eps
    #print(U)
    U = math.exp(-U/T)
    return U

def chooseAtom(iatom,Vlist,Blist): #choose jth atom from ith neighbour list
    #print(Blist)
    #print(Vlist)
    assert (len(Blist) == len(Vlist))
    dictionary = dict(zip(Blist, Vlist))
    sortedFactors = sorted(Blist)
    # generate a weight random number
    seed = random.random()
    count = 0
    for i in range(len(sortedFactors)):
        #condition check
        if (seed < count + sortedFactors[i]):
            #choose jth atom from dictionary
            return int(dictionary.get(sortedFactors[i]))
        else:
            count += sortedFactors[i]
    #return 0

#start MC for bond creation
def Bond_creation(Nb,M):
    #while True:
    Ith = random.choice(atom_id) # The probability to choose ith particle randomly
    Ithindex = atom_id.index(Ith) 
    #if Ith not in crosslink_monomer: 
        #break
    
    sample = []  
    boltzman_factor_list = []
    if Ith not in crosslink_monomer:
        if verlet_list[Ithindex]:
            Wi = 0 # initialize the Wi 
            for i in range(len(verlet_list[Ithindex])):
                #Wi = Wi+ FENE(distance_list[Ithindex][i],K,Rc,eps,T) #summing over all possible bonding partner
                if atom_id[verlet_list[Ithindex][i]] not in crosslink_monomer:
                   wth = FENE(distance_list[Ithindex][i],K,Rc,eps,T)
                   Wi = Wi+ wth #FENE(distance_list[Ithindex][i],K,Rc,eps,T) #summing over all possible bonding partner
                   boltzman_factor_list.append(wth)
                   sample.append(verlet_list[Ithindex][i])# making a list of possible j who can form new crosslink
        else:
            with open("MCoutput.txt", 'a+') as file:
                        file.writelines(["%s no neighbors\n" % (str(Ith))])
                        file.close()
    else: 
        with open("MCoutput.txt", 'a+') as file:
                    file.writelines(["%s no neighbors\n" % (str(Ith))])
                    file.close()
        
    if sample:
        # Iterate over each element in the list and divide by the divisor
        for num in range(len(boltzman_factor_list)):
            boltzman_factor_list[num] = boltzman_factor_list[num]/Wi #boltzman weight for jth neighbour of ith particle
        
        
        Jthindex = chooseAtom(Ithindex,sample,boltzman_factor_list) 
        Jth = atom_id[Jthindex]
        #print(Jthindex,verlet_list[Ithindex])
        
        Wj = 0  # initialize the Wj
        for j in range(len(verlet_list[Jthindex])):
            if atom_id[verlet_list[Jthindex][j]] not in crosslink_monomer:
                Wj = Wj+ FENE(distance_list[Jthindex][j],K,Rc,eps,T)  #summing over all possible bonding partner  
                
            
        Wij = (Wi*Wj)/(Wi+Wj) 
        Z = math.exp(mu/T)
        Bc =  (Pr/Pf)*(M/(Nb+1))*Z*Wij 

        randc = random.random() #random number for creating bond
        if randc < Bc :
            crosslink_bond_id.append(2)
            crosslink_bond1.append(atom_id[Ithindex])
            crosslink_bond2.append(atom_id[Jthindex])
            
            if atom_id[Ithindex] not in crosslink_monomer:     
                crosslink_monomer.append(atom_id[Ithindex])
            if atom_id[Jthindex] not in crosslink_monomer:     
                crosslink_monomer.append(atom_id[Jthindex])
            Nb = Nb + 1    
            M = M - 2
            with open("MCoutput.txt", 'a+') as file:
                        file.writelines(["create bond %s %s\n" % (str(Ith), str(Jth))])
                        file.close()
        #break
        else: 
            with open("MCoutput.txt", 'a+') as file:
                file.writelines(["not created bond %s %s\n" % (str(Ith), str(Jth))])
                file.close()  
        #break
           
    return Nb, M   


#start MC for bond breaking        
def Bond_breaking(Nb,M):
    if crosslink_bond1:
        Ith = random.choice(crosslink_bond1) #choose a bond i-j ith one
        
        Ithindex = crosslink_bond1.index(Ith) #choose a bond i-j jth one
        
        Jthindex = Ithindex
        Jth = crosslink_bond2[Jthindex]
        
        atom_id_pos1 = atom_id.index(Ith) 
        atom_id_pos2 = atom_id.index(Jth) 
        
        Wi = 0 # initialize the Wi
        
        # for i in range(len(verlet_list[atom_id_pos1])): #summing over all possible bonding partner
        #     if verlet_list[atom_id_pos1][i] not in crosslink_monomer : 
        #         Wi = Wi+ FENE(distance_list[atom_id_pos1][i],K,Rc,eps,T)
        
        Wj = 0 # initialize the Wj
        # for j in range(len(verlet_list[atom_id_pos2])): #summing over all possible bonding partner
        #     if verlet_list[atom_id_pos2][j] not in crosslink_monomer :    
        #         Wj = Wj+ FENE(distance_list[atom_id_pos2][j],K,Rc,eps,T)
        
        # Bonded atoms contribution    
        xdis = x[atom_id_pos1] - x[atom_id_pos2]
        xdis = xdis - box_dims_list[0][0]*round(xdis/box_dims_list[0][0])
        ydis = y[atom_id_pos1] - y[atom_id_pos2]
        ydis = ydis - box_dims_list[0][1]*round(ydis/box_dims_list[0][1])
        zdis = z[atom_id_pos1] - z[atom_id_pos2]
        zdis = zdis - box_dims_list[0][2]*round(zdis/box_dims_list[0][2])
        bondeddis = math.sqrt(xdis*xdis+ydis*ydis+zdis*zdis)
        assert(bondeddis < cutoff)
        bondedwij = FENE(bondeddis,K,Rc,eps,T)
        Wi = Wi + bondedwij
        Wj = Wj + bondedwij
        
        Wij = (Wi*Wj)/(Wi+Wj) 
        Z = math.exp(mu/T)
        Bb =  (Pf/Pr)*((Nb)/M/Z/Wij) ### Note: we use Nb instead of Nb + 1 as we are breaking bond.
        
        randb = random.random() #random number for breaking bond
        if randb < Bb :
            del crosslink_bond_id[Ithindex]
            del crosslink_bond1[Ithindex]
            del crosslink_bond2[Jthindex]
            crosslink_monomer.remove(Ith)
            crosslink_monomer.remove(Jth)     
            Nb = Nb - 1
            M = M + 2
            with open("MCoutput.txt", 'a+') as file:
                        file.writelines(["delete bond %s %s\n" % (str(Ith), str(Jth))])
                        file.close()
        else: 
            with open("MCoutput.txt", 'a+') as file:
                        file.writelines(["not delete bond %s %s\n" % (str(Ith), str(Jth))])
                        file.close()  
    return Nb, M

#filesave_no1  = open('/home/tarak/Documents/Rahul/Post-doc/IIT-madras/Dynamic-crosslinking/crosslink_scripts/MC-and-MD-dynamic-bond/bond_creation_with_MC.txt', 'w')
# filesave_no2  = open('bond_with_MC-mu-20.txt', 'w')
breaking_step = 0
creating_step = 0
for MC in range(MCstep):
    random_break_create = random.random()
    if random_break_create > Pf:
        Nb,M = Bond_creation(Nb,M)
        creating_step += 1 
    else:
        Nb,M = Bond_breaking(Nb,M)   
        breaking_step += 1
    # print(MC, Nb)
    #print(MC, len(crosslink_bond1)+15200-15200)     
    #print('%d\t%d' % (MC, len(crosslink_bond1)+15200-15200), file=filesave_no2)
    # print('%d\t%d' % (MC, Nb), file=filesave_no2)
# filesave_no2.close()
# for MC in range(1000):
#     Nb,M = Bond_breaking(Nb,M)
system_file_bond = open("system.data", "r")
bond_contents = system_file_bond.readlines()
#assert(len(crosslink_monomer)==len(Reactive_beads))
print('Current Reactive beads' , len(crosslink_monomer))
# Modify atom id
for atom in range(N_tot):
    if atom_id[atom] in crosslink_monomer:
        bond_contents[28+atom] = str(atom_id[atom])+ ' ' + str(mol_id[atom])+ ' ' + str(2) + ' ' + str(0) + ' ' + str(x1[atom])+ ' ' + str(y1[atom]) + ' ' + str(z1[atom])+ ' '+ str(ix1[atom])+ ' '+ str(iy1[atom])+ ' '+ str(iz1[atom])+ ' \n' 
    else:    
        bond_contents[28+atom] = str(atom_id[atom])+ ' ' + str(mol_id[atom])+ ' ' + str(1) + ' ' + str(0) + ' ' + str(x1[atom])+ ' ' + str(y1[atom]) + ' ' + str(z1[atom])+ ' '+ str(ix1[atom])+ ' '+ str(iy1[atom])+ ' '+ str(iz1[atom])+ ' \n'

del bond_contents[-Nbonds:]
bond_contents[4] = str(int(Nb+U_bond))+ '  bonds\n' 
for number in range(U_bond):
    line_number = 32035 + number
    #bond_contents[line_number] = str(number+1) + ' ' + str(Nbond_id[number]) + ' ' + str(Nbond_1[number]) + ' ' + str(Nbond_2[number]) +'\n'
    bond_contents.append(str(number+1) + ' ' + str(Nbond_id[number]) + ' ' + str(Nbond_1[number]) + ' ' + str(Nbond_2[number]) +'\n')
for number in range(int(Nb)):
    line_number = 32035 + number + U_bond
    #print(number,line_number)
    #bond_contents[line_number] = str(number+1+15200) #+ ' ' + str(crosslink_bond_id[number]) + ' ' + str(crosslink_bond1[number]) + ' ' + str(crosslink_bond2[number]) +'\n'  
    bond_contents.append(str(number+1+U_bond)+ ' ' + str(crosslink_bond_id[number]) + ' ' + str(crosslink_bond1[number]) + ' ' + str(crosslink_bond2[number]) +'\n')
system_file_bond_update = open("system.data", "w")
system_file_bond_update.writelines(bond_contents) 
system_file_bond_update.close()   
end_time = time.time()
elapsed_time = end_time - start_time

print(f"Elapsed time: {elapsed_time:.6f} seconds")   
