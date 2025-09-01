//ABSTRACT BASE CLASS
class MBASE
{
	protected:
	double dx,dy,dt;	//grid spacing, time step
	double rho,mu;	//density and viscosity
	double **u,**v,**P;	//cell centered X velocity, Y velocity, pressure
	double **u_EW,**v_NS;	//advection velocities at the cell faces
	int COUNT;
//--------------------------GCR PART---------------------------------------------------------------------
	double *b,*X,*A;	//sparse COO matrix for the pentadiagonal system
	int *IA,*JA;	//sparse COO matrix for the pentadiagonal system
	double *r,**p,*ARj1,**APj,*beta,*APj2,*ARj1APi,*BP,*BAP;	//used in GCR
	int Z;	//used in GCR (DEFINED IN CONSTRUCTOR)
	void gcr(int N,int NNZ);	//GCR algorithm
//-------------------------------------------------------------------------------------------------------
	public:
			MBASE();	//memory allocation
			~MBASE();	//memory release
			void ini(int count,double Rho,double Mu,double CFL);	//initialize the problem
			void grid_write();	//export grid for Tecplot360
			void write();	//export velocity and pressure field for Tecplot360
			void write_bin(int count);	//export intermediate data in binary format
			void read_bin(string fname);	//import intermediate data
};
MBASE::MBASE()
{
	P=new double*[J+2];
	u_EW=new double*[J+2];
	u=new double*[J+1];
	v=new double*[J+1];
	v_NS=new double*[J+1];
	for(int j=0;j<J+2;j++)
	{
		P[j]=new double[I+2];
		u_EW[j]=new double[I+1];
		if(j<J+1)
		{
			u[j]=new double[I+1];
			v[j]=new double[I+1];
			v_NS[j]=new double[I+2];
		}
	}
//--------------------------GCR PART---------------------------------------------------------------------
	int IMAX=I,JMAX=J;	//maximum requirement of cell center and node
	int NNZ;	//no of non-zero elements in the sparse pentadiagonal matrix
	Z=20;	//no of iterations of the GCR
	NNZ=12+8*(IMAX-2)+8*(JMAX-2)+5*(IMAX-2)*(JMAX-2);	//no of nonzero elements in the pentadiagonal matrix
	IA=new int[NNZ+1];	//storage of sparse matrix by COO manner
	JA=new int[NNZ+1];	//INDEX STARTS FROM 1. BE CAREFULL !!!
	A=new double[NNZ+1];
	p=new double*[Z];
	APj=new double*[Z];
	for(int i=0;i<Z;i++)
	{
		p[i]=new double[IMAX*JMAX+1];
		APj[i]=new double[IMAX*JMAX+1];
	}
	b=new double[IMAX*JMAX+1];
	X=new double[IMAX*JMAX+1];
	r=new double[IMAX*JMAX+1];
	ARj1=new double[IMAX*JMAX+1];
	BP=new double[IMAX*JMAX+1];
	BAP=new double[IMAX*JMAX+1];
	beta=new double[Z];
	APj2=new double[Z];
	ARj1APi=new double[Z];
//-------------------------------------------------------------------------------------------------------
	cout<<"MBASE: MEMORY ALLOCATED"<<endl;
}
MBASE::~MBASE()
{
	for(int j=0;j<J+2;j++)
	{
		delete[] P[j];
		delete[] u_EW[j];
		if(j<J+1)
		{
			delete[] u[j];
			delete[] v[j];
			delete[] v_NS[j];
		}
	}
	delete[] P;
	delete[] u;
	delete[] v;
	delete[] u_EW;
	delete[] v_NS;
//--------------------------GCR PART---------------------------------------------------------------------
	delete[] IA;
	delete[] JA;
	delete[] A;
	for(int i=0;i<Z;i++)
	{
		delete[] p[i];
		delete[] APj[i];
	}
	delete[] p;
	delete[] APj;
	delete[] b;
	delete[] X;
	delete[] r;
	delete[] ARj1;
	delete[] BP;
	delete[] BAP;
	delete[] beta;
	delete[] APj2;
	delete[] ARj1APi;
//-------------------------------------------------------------------------------------------------------
	cout<<"MBASE: MEMORY RELEASED"<<endl;
}
void MBASE::ini(int count,double Rho,double Mu,double CFL)
{
	rho=Rho; mu=Mu;
	dx=WIDTH/I; dy=HEIGHT/J;
	dt=MIN2(dx,dy)*CFL;
	COUNT=count;
	cout<<"MBASE: Re = "<<(rho/mu)<<", CFL = "<<CFL<<", dt = "<<dt<<endl;
}
void MBASE::grid_write()
{
	double x[I+1],y[J+1];
	x[0]=y[0]=0.0;
	for(int i=1;i<=I;i++)
		x[i]=x[i-1]+dx;
	for(int j=1;j<=J;j++)
		y[j]=y[j-1]+dy;
	ofstream p_out("mesh.dat");
	p_out<<"TITLE = \"MESH\""<<endl;
	p_out<<"FILETYPE = GRID"<<endl;
	p_out<<"VARIABLES = \"X\",\"Y\""<<endl;
	p_out<<"ZONE I="<<I+1<<", J="<<J+1<<", DATAPACKING=BLOCK"<<endl;
	for(int j=0;j<=J;j++)	//print X co-ordinates of mesh
	{
		for(int i=0;i<=I;i++)
			p_out<<" "<<x[i];
		p_out<<endl;
	}
	p_out<<endl<<endl;
	for(int j=0;j<=J;j++)	//print Y co-ordinates of mesh
	{
		for(int i=0;i<=I;i++)
			p_out<<" "<<y[j];
		p_out<<endl;
	}
	p_out.close();
	cout<<"MBASE: GRID WRITE SUCCESSFULL"<<endl;
}
void MBASE::write()
{
	ofstream p_out("uvp.dat");
	p_out<<"TITLE = \"FLOW AND PRESSURE FIELD\""<<endl;
	p_out<<"FILETYPE = SOLUTION"<<endl;
	p_out<<"VARIABLES = \"u\",\"v\",\"P\""<<endl;
	p_out<<"ZONE I="<<I+1<<", J="<<J+1<<", DATAPACKING=BLOCK, VARLOCATION=([1,2,3]=CELLCENTERED)"<<endl;
	for(int j=1;j<=J;j++)
	{
		for(int i=1;i<=I;i++)
			p_out<<" "<<u[j][i];
		p_out<<endl;
	}
	p_out<<endl;
	for(int j=1;j<=J;j++)
	{
		for(int i=1;i<=I;i++)
			p_out<<" "<<v[j][i];
		p_out<<endl;
	}
	p_out<<endl;
	for(int j=1;j<=J;j++)
	{
		for(int i=1;i<=I;i++)
			p_out<<" "<<P[j][i];
		p_out<<endl;
	}
	p_out.close();
	cout<<"MBASE: FILE OUTPUT SUCCESSFULL"<<endl;
}
void MBASE::write_bin(int count)
{
	string fname="MBASE_inter_"+to_string(count);
	ofstream p_out(fname);
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_out.write((char *) &u[j][i],sizeof(u[j][i]));
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_out.write((char *) &v[j][i],sizeof(v[j][i]));
	for(int j=0;j<=J+1;j++)
		for(int i=0;i<=I+1;i++)
			p_out.write((char *) &P[j][i],sizeof(P[j][i]));
	for(int j=0;j<=J+1;j++)
		for(int i=0;i<=I;i++)
			p_out.write((char *) &u_EW[j][i],sizeof(u_EW[j][i]));
	for(int j=0;j<=J;j++)
		for(int i=0;i<=I+1;i++)
			p_out.write((char *) &v_NS[j][i],sizeof(v_NS[j][i]));
	p_out.close();
	cout<<"MBASE: INTERMEDIATE FILE OUTPUT SUCCESSFULL"<<endl;
}
void MBASE::read_bin(string fname)
{
	ifstream p_in(fname);
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_in.read((char *) &u[j][i],sizeof(u[j][i]));
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_in.read((char *) &v[j][i],sizeof(v[j][i]));
	for(int j=0;j<=J+1;j++)
		for(int i=0;i<=I+1;i++)
			p_in.read((char *) &P[j][i],sizeof(P[j][i]));
	for(int j=0;j<=J+1;j++)
		for(int i=0;i<=I;i++)
			p_in.read((char *) &u_EW[j][i],sizeof(u_EW[j][i]));
	for(int j=0;j<=J;j++)
		for(int i=0;i<=I+1;i++)
			p_in.read((char *) &v_NS[j][i],sizeof(v_NS[j][i]));
	p_in.close();
	cout<<"MBASE: SOLUTION INITIALIZED SUCCESSFULLY"<<endl;
}
