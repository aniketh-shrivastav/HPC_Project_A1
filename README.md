# Multifractal Analysis of River Networks using FMA

## Overview  
This project implements the **Fixed-Mass Algorithm (FMA)** to study the multifractal structure of river networks.  
In FMA, instead of fixing the cell size, we fix the number of points (mass) and measure the spatial scale that contains them.  
This allows us to capture both dense and sparse regions of a river basin and compute the **generalized fractal dimensions (Dq)**, which are important for hydrological modeling and flood forecasting.  

---

## Algorithm (FMA)  
1. Generate or input `N` points representing the river basin.  
2. For each point, compute distances to all other points.  
3. Sort the distances to find the radius containing the first `p` neighbors.  
4. For different mass values `p` and moments `q`, compute the partition functions.  
5. Perform linear regression on log–log plots to obtain τ(q) and Dq.  

---

## Profiling 
To understand performance bottlenecks, the code was instrumented with a **custom profiler** that measures:  
- Number of function calls  
- Total execution time per function  
- Average execution time per call  

**How profiling was done:**  
- A `ScopedTimer` object was added at the beginning of each major function.  
- When the function starts, the timer records the time.  
- When the function ends, the timer records the duration and updates global statistics.  
- At the end of execution, a profiling report is printed with total time spent in each function.

 **Time Complexity**
 O((N^2)logN + QKN)

 **Space Complexity**
 O(N^2)

**To Compile:** 
g++ -O2 -std=c++17 fma_sequential.cpp -o fma_sequential  

**To run:**  
./fma_sequential
