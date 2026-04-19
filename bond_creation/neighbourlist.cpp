#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <sstream>
#include <cmath>
struct Atom {
    int id;
    int molid;
    int type;
    double x, y, z;
};

struct Length {
    double xl, xh;
    //char lo , hi ;
};

int main(int argc, char* argv[]) {
    if (argc != 6) {
        std::cerr << "Usage: " << argv[0] << " <monomer> <normal bonds> <cutoff> needed as input" << std::endl;
        return 1;
    }

    int Natoms = std::atoi(argv[1]); // Convert command-line argument to an integer
    int monomer = std::atoi(argv[2]); // Convert command-line argument to an integer
    int phys_cross = std::atoi(argv[3]); // Convert command-line argument to an integer
    int Ubonds = std::atoi(argv[4]); // Convert command-line argument to an integer
    double cutoff = std::atof(argv[5]); // Convert command-line argument to a double
    // Your C++ program logic here...
    std::cout << "Output in c++ code start:-------------- " << std::endl;
    std::cout << "Total particles: " << Natoms << std::endl;
    std::cout << "Total monomer: " << monomer << std::endl;
    std::cout << "Total physical crosslinkers: " << phys_cross << std::endl;
    std::cout << "Normal_bonds: " << Ubonds << std::endl;
    std::cout << "neighbour_cutoff: " << cutoff << std::endl;
    // Get the starting clock time
    clock_t start = clock();


    std::ifstream inputFile("traj-current.lammpstrj");   // Open input file
    if (!inputFile) {
        std::cerr << "Failed to open the input file." << std::endl;
        return 1;
    }
    //int  Natoms = 10000 ;
    //int  Ubonds = 9500 ;
    std::string line;
    std::vector<Atom> atoms;
    //std::vector<Length> lengths;
    std::vector<double> box;
    std::vector<double> xpos;
    std::vector<double> ypos;
    std::vector<double> zpos;
    // Skip header lines

    int time = -1; // Declare time in the outer scope and initialize it

    for (int i = 0; i < 2; ++i) { // You need to read two lines
        std::getline(inputFile, line);
        if (i == 1) { // On the second iteration, extract the timestep value
            std::istringstream isstime(line);
            isstime >> time;
        }
    }

    std::cout << "Current timestep in c++ file: " << time << std::endl;

    for (int i = 0; i < 3; ++i) {
        std::getline(inputFile, line);
    }
    
    
    // Read and parse Length lines
    for (int i = 0; i < 3; ++i) {
        std::getline(inputFile, line);
        Length length;
        std::istringstream issl(line);
        issl >> length.xl >> length.xh; // >> length.lo >> length.hi ; 
        //lengths.push_back(length);
        //lengths.push_back(length.xh-length.xl)
        box.push_back(length.xh-length.xl) ;
        
    }
    //std::cout << box[2] << "\n";

    for (int i = 0; i < 1; ++i) {
        std::getline(inputFile, line);
    }

    int count = 0;
    // Read and parse atom lines
    while (std::getline(inputFile, line)) {
        Atom atom;
        std::istringstream iss(line);
        iss >> atom.id >> atom.molid >> atom.type >> atom.x >> atom.y >> atom.z;
        //atoms.push_back(atom);
        xpos.push_back(atom.x);
        ypos.push_back(atom.y);
        zpos.push_back(atom.z);
        if (count == Natoms-1) 
        {
        	break ; 
        }
        count = count + 1 ;
    }
    std::cout << "Box Length: " << "Lx = " << box[0]<< " Ly = " << box[1] << " Lz = " << box[2]<<std::endl;
    inputFile.close();
    int i = 0 ;
    // Print the extracted coordinates
    //for (const Atom& atom : atoms) {
    //for (int i = 0; i < Natoms; ++i) {
       // std::cout << "Atom ID: " << atom.molid << "," <<atom.id << ", Coordinates: (" << atom.x << ", " << atom.y << ", " << atom.z << ")\n";
        //std::cout << xpos[i] << '\t' <<ypos[i] << '\t' << zpos[i]<< "\n";
        //i = i + 1 ;
    //}


    //int i;
    int chain_length = monomer/(monomer-Ubonds) ;
    std::cout << "Chain length in no crosslink state is: " << chain_length << std::endl;
    int j ;
    //double cutoff = 1.49;
    // Create the neighbor list
    std::vector<std::vector<int>> neighborList(Natoms);
    std::vector<std::vector<double>> distanceList(Natoms);

    for (int i = 0; i < monomer; ++i) 
       {
	if (i< monomer && (i+1) % chain_length == 0)  
		{
		for (int j = i+1; j < Natoms; ++j) 
			{
	 			double dx = xpos[i]-xpos[j] ;
				dx = dx - box[0]*round(dx/box[0]) ;
				double dy = ypos[i]-ypos[j] ;
				dy = dy - box[1]*round(dy/box[1]) ;
				double dz = zpos[i]-zpos[j] ;
				dz = dz - box[2]*round(dz/box[2]) ;
				double distance = sqrt(dx * dx + dy * dy + dz * dz);
				if (distance < cutoff) 
					{
		            		neighborList[i].push_back(j);
					neighborList[j].push_back(i);
					distanceList[i].push_back(distance);
					distanceList[j].push_back(distance);
					}
			}
		}
	else if (i< monomer && (i+1) % chain_length != 0)
		{
		for (int j = i+2; j < Natoms; ++j) 
			{
	 			double dx = xpos[i]-xpos[j] ;
				dx = dx - box[0]*round(dx/box[0]) ;
				double dy = ypos[i]-ypos[j] ;
				dy = dy - box[1]*round(dy/box[1]) ;
				double dz = zpos[i]-zpos[j] ;
				dz = dz - box[2]*round(dz/box[2]) ;
				double distance = sqrt(dx * dx + dy * dy + dz * dz);
				if (distance < cutoff) 
					{
		            		neighborList[i].push_back(j);
					neighborList[j].push_back(i);
					distanceList[i].push_back(distance);
					distanceList[j].push_back(distance);
					}
			}
 		} 

	else if (i>= monomer)
              {
		for (int j = i+1; j < Natoms; ++j)

		      {
	 			double dx = xpos[i]-xpos[j] ;
				dx = dx - box[0]*round(dx/box[0]) ;
				double dy = ypos[i]-ypos[j] ;
				dy = dy - box[1]*round(dy/box[1]) ;
				double dz = zpos[i]-zpos[j] ;
				dz = dz - box[2]*round(dz/box[2]) ;
				double distance = sqrt(dx * dx + dy * dy + dz * dz);
				if (distance < cutoff) 
					{
		            		neighborList[i].push_back(j);
					neighborList[j].push_back(i);
					distanceList[i].push_back(distance);
					distanceList[j].push_back(distance);
					}
			}
	      }
		    
	}
	

    //std::cout << neighborList[1].size() << "\n";

  // Create an ofstream object to write to a file
    std::ofstream outputFile1("neighbourlist.txt");

   for (int i = 0; i < Natoms; ++i)
	{
		for (int j = 0; j < neighborList[i].size(); ++j) 
		{	
			outputFile1 << neighborList[i][j] ;
			outputFile1 << "\t";
		}
		outputFile1 << std::endl;
	}

   // Close the file
    outputFile1.close();

    //std::cout << "List2:" << std::endl;
    
   std::ofstream outputFile("distancelist.txt");

    for (int i = 0; i < Natoms; ++i)
	{
		for (int j = 0; j < distanceList[i].size(); ++j) 
		{	
			outputFile << distanceList[i][j] ;
			outputFile << "\t";
		}
		outputFile << std::endl;;
	}

      outputFile.close();
    // Get the ending clock time
    //clock_t end = clock();

    // Calculate the elapsed time in seconds
    //double elapsed_time = double(end - start) / CLOCKS_PER_SEC;

    //std::cout << "Time taken: " << elapsed_time << " seconds" << std::endl;
    std::cout << "Output in c++ code end--------------- " << std::endl;
    return 0;
}

