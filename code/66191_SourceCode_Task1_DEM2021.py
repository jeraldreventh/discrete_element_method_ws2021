''' 
Discrete Element Method  Assignment-1
Hexagonal Grid and Neighbour search
'''

# Imports libraries
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import time

# Class to create a Hexagonal grid
class createHexaGrid:

    def createGrid(self,grid_x, grid_y, r):

        grid_points = []                       
        
        # Algorithm to generate Hexagonal grid
        index = 0
        for i in np.arange(0,grid_x,1):
            for j in np.arange(0,grid_y,1):
                if(j%2):
                    xij = i
                else:
                    xij = i + r
                yij = np.sqrt(3)/2 * j
                grid_points.append([xij,yij,index])
                index += 1			
        return np.array(grid_points).reshape(-1,3)
    
    def plot(self,grid_points,m,n,diff,r,pos,size,title):

    # Function to plot the hexagonal grid

        fig,ax = plt.subplots()
        offset = 0.5 
        ax.set_aspect(1)
        x,y,z = grid_points[:,0],grid_points[:,1],grid_points[:,2].astype(int)
        if len(x) != 0:
            ax.set_xlim(min(x)-offset, max(x)+ 2*offset)
            ax.set_ylim(min(y)-offset, max(y)+ 2*offset)
        ax.set_xticks(np.arange(0,m+1,diff))
        ax.set_yticks(np.arange(0,n,diff))
        ax.set_title('{}' .format(title))
        ax.set_ylabel('y_axis')
        ax.set_xlabel('x_axis')

        for i,j in zip(x,y):
            ax.add_artist(plt.Circle((i,j), r, color='k')) # Particles are made
        
        for i,j,k in zip(x,y,z):
            corr = pos                                     # Numbering in the centre
            ax.annotate(str(k),  xy=(i + corr, j + corr),color='w',fontsize = size)
        plt.savefig('{}.png' .format(title))
        plt.show()

class Filtergird:

    def fixed_filtering(self,grid_points_1,tol,cordx,cordy):

        filtered_particles = []
        x,y = grid_points_1[:,0],grid_points_1[:,1]
        
        for i in range(len(x)):
            d1 = (x[i]-cordx)**2
            d2 = (y[i]-cordy)**2
            d = d1+d2
            distance = np.sqrt(d)
            
            if distance <= tol:
                filtered_particles.append([x[i],y[i],i])
        return np.array(filtered_particles).reshape(-1,3)

    def random_filtering(self,filtered_particles,probability):

        filtered_particles = pd.DataFrame(filtered_particles)
        randfiltered_particles = filtered_particles.sample(frac =1-probability,random_state = 0)
        return np.array(randfiltered_particles).reshape(-1,3)

class Neighbour_search:

    def brute_force(self,input_particles,r):

        particle = []
        neighbouring_particles = []
        x,y,z = input_particles[:,0],input_particles[:,1],input_particles[:,2]
        
        for i,j,k in zip(x,y,z):
            particle.append(k)
            temp_storage = [] 
            
            for ii,jj,kk in zip(x,y,z):
                if i != ii:
                    d1 = (ii-i)**2
                    d2 = (jj-j)**2
                    distance =np.sqrt(d1 + d2)
                
                    #if distance != 0 and distance <= 2.5*r:
                    if distance <= 2.5*r:
                        temp_storage.append(kk)
            
            neighbouring_particles.append(temp_storage)
        
        return particle,neighbouring_particles
    
    def grid_search(self,input_particles,r):

        particle = []
        neighbouring_particles = []
        x,y,z = input_particles[:,0],input_particles[:,1],input_particles[:,2]
        x_roundup,y_roundup = np.floor(x),np.floor(y) 
        
        for l,(i,j,k) in enumerate(zip(x,y,z)):
            particle.append(k)
            temp_storage = [] 

            for m,(ii,jj,kk) in enumerate(zip(x,y,z)):
                if i != ii:
                    if (x_roundup[l] - 1 <= x_roundup[m]  and x_roundup[l] + 1 >= x_roundup[m]) and (y_roundup[l] - 1 <= y_roundup[m]  and y_roundup[l] + 1 >= y_roundup[m]):
                        d1 = (ii-i)**2
                        d2 = (jj-j)**2
                        distance =np.sqrt(d1 + d2)
                        if distance <= 2.5*r:
                            temp_storage.append(kk)
            
            neighbouring_particles.append(temp_storage)
        
        return particle,neighbouring_particles
                    

    def time_vs_nParticles(self,N):
        
        # Plots for time vs number of particles in the system N 
        # As the time taken to perform neighbour search on a full grid was larger,
        # the grid was fixed filtered for every n at a distance of > n/4 from (n/2,n/2) {Ex: for n = 20, d > 5, reference point(10,10)}
        n_particles = []
        total_time_BF = []
        total_time_GS = []
        grid_size = N
        for i in grid_size:
            '''grid_points2 = make_grid.createGrid(i, i, 0.5)
            n_particles.append(grid_points2.shape[0])
            start_time = time.time()
            particle,neighbouring_particles = search_grid.brute_force(grid_points2,0.5)
            total_time.append(time.time()-start_time)'''
            grid_points2 = make_grid.createGrid(i, i, 0.5)
            filtered_particles1 = filter_grid.fixed_filtering(grid_points2,i/4,i/2,i/2)
            n_particles.append(filtered_particles1.shape[0])
            start_time = time.time()
            search_grid.brute_force(filtered_particles1,0.5)
            total_time_BF.append(time.time()-start_time)
            start_time = time.time()
            search_grid.grid_search(filtered_particles1,0.5)
            total_time_GS.append(time.time()-start_time)

        # Write to a file
        with open('NumParticlesVStime.txt' , 'w') as f:
            print('Comparision table',file=f)
            print('No particles \t Brute force \t Grid search',file=f)
            for j in range(len(n_particles)):
                print('{} \t {} \t {}'.format(n_particles[j],total_time_BF[j],total_time_GS[j]),file=f)

        # Plots
        plt.figure(1)
        plt.title('Time vs number of particles')
        plt.xlabel('particles')
        plt.ylabel('time(seconds)')
        plt.plot(n_particles,total_time_BF,'o-',label='Brute force')
        plt.plot(n_particles,total_time_GS,'o--',label='Grid search')
        plt.legend()
        plt.savefig('TimeVSnumparticles.png')
        # Plot in log scale
        plt.figure(2)
        plt.title('Time vs number of particles')
        plt.xlabel('log(particles)')
        plt.ylabel('log(time)')
        plt.loglog(n_particles,total_time_BF,'o-',label='Brute force')
        plt.loglog(n_particles,total_time_GS,'o-',label='Grid search')
        plt.legend()
        plt.savefig('TimeVSnumparticles(logscale).png')
        plt.show()

        return n_particles,total_time_BF,total_time_GS

    def time_vs_probability(self,grid_size,prob):
        # Plot time t vs 1 - Probability
        # Here the program will run for 132 different configurations
        total_time_BF = []
        total_time_GS = []
        N = grid_size
        P1 = prob
        for i in N:
            temp_storage_BF = []
            temp_storage_GS = []
            for j in P1:

                grid_points2 = make_grid.createGrid(i, i, 0.5)
                filtered_particles1 = filter_grid.fixed_filtering(grid_points2,i/4,i/2,i/2)
                randfiltered_particles1 = filter_grid.random_filtering(filtered_particles1,j)
                start_time = time.time()
                search_grid.brute_force(randfiltered_particles1,0.5)
                temp_storage_BF.append(time.time()-start_time)
                start_time = time.time()
                search_grid.grid_search(randfiltered_particles1,0.5)
                temp_storage_GS.append(time.time()-start_time)
            total_time_BF.append(temp_storage_BF)
            total_time_GS.append(temp_storage_GS)
        
        # write to a file
        with open('TimeVSprobability.txt' , 'w') as f:
            print('Comparision table',file=f)
            print('For P = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]',file=f)
            print('Grid size \t Brute force \t Grid search',file=f)
            for k,(l,m) in enumerate(zip(total_time_BF,total_time_GS)):
                print('For N = {} \t {} \t {}'.format(N[k],l,m),file=f)
                
        for k,(l,m) in enumerate(zip(total_time_BF,total_time_GS)):
            
            # Plot
            plt.figure(k)
            plt.title('Time vs Probability (N = %d)' % N[k])
            plt.xlabel('Probability')
            plt.ylabel('time(seconds)')
            plt.plot(P1,l,'o-',label='Brute force')
            plt.plot(P1,m,'o--',label='Grid search')
            plt.legend()
            # Plot log scale
            # Uncomment it for log scale plots
            '''plt.figure(k+1)
            plt.title('Time vs Probability (N = %d)' % N[k])
            plt.xlabel('log(Probability)')
            plt.ylabel('log(time)')
            plt.loglog(P1,l,'o',label='Brute force')
            plt.loglog(P1,m,'o',label='Grid search')
            plt.savefig('TimeVSProbability_logscale (N = %d).png' % N[k])'''
            plt.savefig('TimeVSProbability (N = %d).png' % N[k])
            plt.show()
        return total_time_BF,total_time_GS  


# Calling the functions

make_grid = createHexaGrid()
filter_grid = Filtergird()
search_grid = Neighbour_search()

#segment-1 of task1
grid_points = make_grid.createGrid(10, 10, 0.5)            # Grid dimension and radius 
print('\n===========================================================================\n')
print('Segment -1 of task1')
print('Created 10 x 10 Hexagonal grid')
print('\n===========================================================================\n')
make_grid.plot(grid_points,10,10,2,0.5,-0.05,10,'Hexagonal Grid 10 x 10')           # Coardinates and radius
# Annotation position adjustment for 10 x 10: -0.05 and -0.40 for 20 x 20

#segment-2 of task1
grid_points1 = make_grid.createGrid(20, 20, 0.5)
print('\n===========================================================================\n')
print('Segment -2a of task1')
print('Created 20 x 20 Hexagonal grid')
print('\n===========================================================================\n') 
make_grid.plot(grid_points1,20,20,2.5,0.5,-0.4,8,'Hexagonal Grid 20 x 20')
filtered_particles = filter_grid.fixed_filtering(grid_points1,5,10,10)
print('\n===========================================================================\n') 
print('Segment -2b of task1')
print('Filter particles from (10,10) with distance > 5')
print('Filtered particles')
print(filtered_particles)
print('\n===========================================================================\n') 
make_grid.plot(filtered_particles,20,20,2.5,0.5,-0.4,8,'Hexagonal Grid 20 x 20(Fixed filtered)')
print('\n===========================================================================\n') 
print('Segment -2c of task1')
print('Filter particles with respect to Probability = [0.0,0.3,0.5,0.8,1.0]')
print('Filtered particles - Random filter')
P = [0.0,0.3,0.5,0.8,1.0]
for i in P:
    randfiltered_particles = filter_grid.random_filtering(filtered_particles,i)
    X = str('Hexagonal Grid 20 x 20 (Random filter at P = %.1f)' % i)
    print('Hexagonal Grid 20 x 20 (Random filter at P = %.1f)' % i)
    print(randfiltered_particles)
    make_grid.plot(randfiltered_particles,20,20,2.5,0.5,-0.4,7,X)
print('\n===========================================================================\n')

#segment-3 of task1
print('\n===========================================================================\n')
print('Implemented brute force and neighbour search')
print('***************************Comparision table*********************************')
print('Particle ID \t Brute force \t Grid search')
particle,neighbouring_particles = search_grid.brute_force(filtered_particles,0.5)
particle1,neighbouring_particles1 = search_grid.grid_search(filtered_particles,0.5)
for i in range(len(particle)):
    print('{} \t {} \t {}'.format(particle[i],neighbouring_particles[i],neighbouring_particles1[i]))
    
# Write to a file
with open('CorrectnessofImplementation.txt' , 'w') as f:
    print('Comparision table',file=f)
    print('Particle no \t Brute force \t Grid search',file=f)
    for i in range(len(particle)):
        print('{} \t {} \t {}'.format(particle[i],neighbouring_particles[i],neighbouring_particles1[i]),file=f)


print('\n===========================================================================\n')

#segment-4 of task1
print('\n===========================================================================\n')
print('Plot for time t vs number of particles for both cases')
N = [2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
n_particles,total_time_BF,total_time_GS = search_grid.time_vs_nParticles(N)
print('***************************Comparision table*********************************')
print('No particles \t Brute force \t Grid search')
for j in range(len(n_particles)):
    print('{} \t {} \t {}'.format(n_particles[j],total_time_BF[j],total_time_GS[j]))
print('\n===========================================================================\n')

#segment-5 of task1
print('Plot for time t vs probability for both cases')
N = [2, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
P1 = np.arange(0.0,1.1,0.1)
total_time_BF,total_time_GS = search_grid.time_vs_probability(N,P1)
print('\n===========================================================================\n')
input('\nPress Key to Finish\n')
