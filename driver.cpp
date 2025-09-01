//SOLUTION OF NAVIER STOKES EQUATION IN A CONSERVATIVE FINITE DIFFERENCE DISCRETIZATION TECHNIQUE IN A COLOCATED GRID USING A BALANCED FORCE METHOD.
#include<iostream>
#include<fstream>
#include<cmath>
#include<string>
#define EPS 1e-6
using namespace std;
const int I=129,J=129;	//no of grids in i and j directions
const double WIDTH=1.0,HEIGHT=1.0;	//domain size
#include "cfd_solvers.h"
#include "mbase.cpp"
#include "gcr.cpp"
#include "NS.cpp"
int main()
{
	int CNT=0;
	NS ms;
	ms.MBASE::ini(CNT,1000.0,1.0,0.9);	//count,rho,mu,CFL
	ms.NS::ini();
	ms.grid_write();
	for(int COUNT=CNT;;COUNT++)	//infinite loop
	{
		ms.solve();
		if(((COUNT%50)==0)&&(COUNT!=CNT))
		{
			ms.write();
			ms.MBASE::write_bin(COUNT);
			ms.NS::write_bin(COUNT);
		}
	}
	return 0;
}
