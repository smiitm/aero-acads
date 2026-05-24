CFD Assignment: Fire Front Propagation Using Level Set Method

This project simulates fire front propagation using Eulerian (Level Set) methods and compares it with a Lagrangian approach. 

This project uses numpy and matplotlib libraries, they can be installed using pip :
pip install numpy matplotlib

To run the code :
- Navigate to the project directory containing the code files.
- execute python main.py in terminal

Code files :
- gradient.py calculates gradients which are used inside time loop in solver.py
- solver.py takes in intitial fronts and runs the simulation till given timestamps
- main.py uses solver.py to simulate 4 cases and plots results

- there are 6 csv files in \lagrangian-results, they are contours extracted from paper for case1.

