//NAVIER-STOKES SOLVER
class NS:public MBASE
{
	protected:
	double **us,**vs;	//cell centered imtermediate velocity field
	double **u_adv_EW,**v_adv_EW,**u_adv_NS,**v_adv_NS;	//interpolated velocities at the cell faces using advection scheme
	double **D_x,**A_x,**D_y,**A_y;	//cell centered diffusion and advection term for the x and y momentum equations
	double **P_x,**P_y;	//cell centered pressure gradient for x and y momentum equations
	double **A_x_prev,**A_y_prev;	//advection term for previous time step
	double u_b,u_t,v_l,v_r;	//tangential velocity boundary condition
	double dxi,dyi,dx2i,dy2i,dxdyi;	//constants frequently required in discretization
	double Am,Bm,Cm,Dm,Em;	//coefficients of the pentadiagonal matrix form
	double k1x,k2x,k1y,k2y,kt;	//momentum equation constants

	void vel_bc();	//Dirichlet velocity boundary condition
	void ghost();	//ghost nodes update for velocity field
	void P_bc();	//pressure boundary condition(ghost nodes are handled here)
	void diff_gradP();	//calculate the diffusion and pressure gradient terms for both x and y momentum equations
	void advection();	//calculate the advection term for both x and y momentum equations
	void x_mom();	//solve the x momentum equation
	void y_mom();	//solve the y momentum equation
	void mom_solve();	//algorithm for the coupled momentum equations
	void calc_fc();	//calculate face centered velocities
	void Press();	//solve the pressure Poisson equation
	void update();	//velocity and pressure update
	void continuity();	//calculate the continuity
	public:
			NS();	//memory allocation
			~NS();	//memory release
			void ini();	//initialize the problem
			void solve();	//solver algorithm
			void write_bin(int count);	//export intermediate file in binary format
			void read_bin(string fname);	//import intermediate data
};
NS::NS()
{
	us=new double*[J+1];
	vs=new double*[J+1];
	u_adv_EW=new double*[J+1];
	u_adv_NS=new double*[J+1];
	v_adv_EW=new double*[J+1];
	v_adv_NS=new double*[J+1];
	D_x=new double*[J+1];
	D_y=new double*[J+1];
	A_x=new double*[J+1];
	A_y=new double*[J+1];
	A_x_prev=new double*[J+1];
	A_y_prev=new double*[J+1];
	P_x=new double*[J+1];
	P_y=new double*[J+1];
	for(int j=0;j<J+1;j++)
	{
		us[j]=new double[I+1];
		vs[j]=new double[I+1];
		u_adv_EW[j]=new double[I+1];
		u_adv_NS[j]=new double[I+1];
		v_adv_EW[j]=new double[I+1];
		v_adv_NS[j]=new double[I+1];
		D_x[j]=new double[I+1];
		D_y[j]=new double[I+1];
		A_x[j]=new double[I+1];
		A_y[j]=new double[I+1];
		A_x_prev[j]=new double[I+1];
		A_y_prev[j]=new double[I+1];
		P_x[j]=new double[I+1];
		P_y[j]=new double[I+1];
	}
	cout<<"NS: MEMORY ALLOCATED"<<endl;
}
NS::~NS()
{
	for(int j=0;j<J+1;j++)
	{
		delete[] us[j];
		delete[] vs[j];
		delete[] u_adv_EW[j];
		delete[] u_adv_NS[j];
		delete[] v_adv_EW[j];
		delete[] v_adv_NS[j];
		delete[] D_x[j];
		delete[] D_y[j];
		delete[] A_x[j];
		delete[] A_y[j];
		delete[] A_x_prev[j];
		delete[] A_y_prev[j];
		delete[] P_x[j];
		delete[] P_y[j];
	}
	delete[] us;
	delete[] vs;
	delete[] u_adv_EW;
	delete[] u_adv_NS;
	delete[] v_adv_EW;
	delete[] v_adv_NS;
	delete[] D_x;
	delete[] D_y;
	delete[] A_x;
	delete[] A_y;
	delete[] A_x_prev;
	delete[] A_y_prev;
	delete[] P_x;
	delete[] P_y;
	cout<<"NS: MEMORY RELEASED"<<endl;
}
void NS::ini()
{
	dxi=pow(dx,-1); dyi=pow(dy,-1);
	dx2i=pow(dx,-2); dy2i=pow(dy,-2); dxdyi=pow((dx*dy),-1);
	k1x=dt*dx2i; k1y=dt*dy2i;
	k2x=0.5*k1x; k2y=0.5*k1y;
	kt=0.125*dt*dxdyi;
	vel_bc();	//specification of velocity boundary condition
	ghost();	//specification of ghost node values
}
void NS::vel_bc()
{
	u_b=v_l=v_r=0.0; u_t=1.0;	//tangential velocity boundary condition
	for(int i=1;i<=I;i++)
	{
		v_NS[0][i]=v_adv_NS[0][i]=0.0; v_NS[J][i]=v_adv_NS[J][i]=0.0;	//bottom and top boundary
		u_adv_NS[0][i]=u_b; u_adv_NS[J][i]=u_t;
	}
	for(int j=1;j<=J;j++)
	{
		u_EW[j][0]=u_adv_EW[j][0]=0.0; u_EW[j][I]=u_adv_EW[j][I]=0.0;	//left and right boundary
		v_adv_EW[j][0]=v_l; v_adv_EW[j][I]=v_r;
	}
}
void NS::ghost()
{
	for(int j=1;j<J;j++)	//left and right boundary
	{
		v_NS[j][0]=2.0*v_l-v_NS[j][1];
		v_NS[j][I+1]=2.0*v_r-v_NS[j][I];
	}
	for(int i=1;i<I;i++)	//bottom and top boundary
	{
		u_EW[0][i]=2.0*u_b-u_EW[1][i];
		u_EW[J+1][i]=2.0*u_t-u_EW[J][i];
	}
}
void NS::P_bc()
{
	double rx=rho*dx/dt,ry=rho*dy/dt;
	for(int j=1;j<=J;j++)
	{
		P[j][0]=P[j][1]-rx*u_EW[j][0];	//left boundary
		P[j][I+1]=P[j][I]+rx*u_EW[j][I];	//right boundary
	}
	for(int i=1;i<=I;i++)
	{
		P[0][i]=P[1][i]-ry*v_NS[0][i];	//bottom boundary
		P[J+1][i]=P[J][i]+ry*v_NS[J][i];	//top boundary
	}
}
void NS::diff_gradP()
{
	for(int j=1;j<=J;j++)
	{
		for(int i=1;i<=I;i++)
		{
			if((i==1)&&(j==1))	//bottom left corner point
			{
				D_x[1][1]=2.0*dx2i*mu*(u[1][2]-u[1][1])+dy2i*(mu*(u[2][1]-u[1][1])-2.0*mu*(u[1][1]-u_b))
						+0.25*dxdyi*mu*(v[1][1]+v[1][2]+v[2][1]+v[2][2]-4.0*v_l);
				D_y[1][1]=2.0*dy2i*mu*(v[2][1]-v[1][1])+dx2i*(mu*(v[1][2]-v[1][1])-2.0*mu*(v[1][1]-v_l))
						+0.25*dxdyi*mu*(u[1][1]+u[2][1]+u[1][2]+u[2][2]-4.0*u_b);
				P_x[1][1]=0.5*dxi*(P[1][2]-P[1][1]);
				P_y[1][1]=0.5*dyi*(P[2][1]-P[1][1]);
			}
			else if((i==I)&&(j==1))	//bottom right corner point
			{
				D_x[1][I]=-2.0*dx2i*mu*(u[1][I]-u[1][I-1])+dy2i*(mu*(u[2][I]-u[1][I])-2.0*mu*(u[1][I]-u_b))
						+0.25*dxdyi*mu*(4.0*v_r-v[1][I]-v[1][I-1]-v[2][I]-v[2][I-1]);
				D_y[1][I]=2.0*dy2i*mu*(v[2][I]-v[1][I])+dx2i*(2.0*mu*(v_r-v[1][I])-mu*(v[1][I]-v[1][I-1]))
						-0.25*dxdyi*mu*(u[1][I]+u[1][I-1]+u[2][I]+u[2][I-1]-4.0*u_b);
				P_x[1][I]=0.5*dxi*(P[1][I]-P[1][I-1]);
				P_y[1][I]=0.5*dyi*(P[2][I]-P[1][I]);
			}
			else if((i==1)&&(j==J))	//top left corner point
			{
				D_x[J][1]=2.0*dx2i*mu*(u[J][2]-u[J][1])+dy2i*(2.0*mu*(u_t-u[J][1])-mu*(u[J][1]-u[J-1][1]))
						-0.25*dxdyi*mu*(v[J][1]+v[J][2]+v[J-1][1]+v[J-1][2]-4.0*v_l);
				D_y[J][1]=-2.0*dy2i*mu*(v[J][1]-v[J-1][1])+dx2i*(mu*(v[J][2]-v[J][1])-2.0*mu*(v[J][1]-v_l))
						+0.25*dxdyi*mu*(4.0*u_t-u[J][1]-u[J][2]-u[J-1][1]-u[J-1][2]);
				P_x[J][1]=0.5*dxi*(P[J][2]-P[J][1]);
				P_y[J][1]=0.5*dyi*(P[J][1]-P[J-1][1]);
			}
			else if((i==I)&&(j==J))	//top right corner point
			{
				D_x[J][I]=-2.0*dx2i*mu*(u[J][I]-u[J][I-1])+dy2i*(2.0*mu*(u_t-u[J][I])-mu*(u[J][I]-u[J-1][I]))
						-0.25*dxdyi*mu*(4.0*v_r-v[J][I]-v[J][I-1]-v[J-1][I]-v[J-1][I-1]);
				D_y[J][I]=-2.0*dy2i*mu*(v[J][I]-v[J-1][I])+dx2i*(2.0*mu*(v_r-v[J][I])-mu*(v[J][I]-v[J][I-1]))
						-0.25*dxdyi*mu*(4.0*u_t-u[J][I]-u[J][I-1]-u[J-1][I]-u[J-1][I-1]);
				P_x[J][I]=0.5*dxi*(P[J][I]-P[J][I-1]);
				P_y[J][I]=0.5*dyi*(P[J][I]-P[J-1][I]);
			}
			else if(i==1)	//left boundary
			{
				D_x[j][1]=2.0*dx2i*mu*(u[j][2]-u[j][1])+dy2i*(mu*(u[j+1][1]-u[j][1])-mu*(u[j][1]-u[j-1][1]))
						+dxdyi*(mu*(0.25*(v[j+1][1]+v[j+1][2]+v[j][1]+v[j][2])-v_l)-mu*(0.25*(v[j][1]+v[j][2]+v[j-1][1]+v[j-1][2])-v_l));
				D_y[j][1]=2.0*dy2i*(mu*(v[j+1][1]-v[j][1])-mu*(v[j][1]-v[j-1][1]))+dx2i*(mu*(v[j][2]-v[j][1])-2.0*mu*(v[j][1]-v_l))
						+0.25*dxdyi*mu*(u[j+1][1]+u[j+1][2]-u[j-1][1]-u[j-1][2]);
				P_x[j][1]=0.5*dxi*(P[j][2]-P[j][1]);
				P_y[j][1]=0.5*dyi*(P[j+1][1]-P[j-1][1]);
			}
			else if(i==I)	//right boundary
			{
				D_x[j][I]=-2.0*dx2i*mu*(u[j][I]-u[j][I-1])+dy2i*(mu*(u[j+1][I]-u[j][I])-mu*(u[j][I]-u[j-1][I]))
						+dxdyi*(mu*(v_r-0.25*(v[j][I]+v[j][I-1]+v[j+1][I]+v[j+1][I-1]))-mu*(v_r-0.25*(v[j][I]+v[j][I-1]+v[j-1][I]+v[j-1][I-1])));
				D_y[j][I]=2.0*dy2i*(mu*(v[j+1][I]-v[j][I])-mu*(v[j][I]-v[j-1][I]))+dx2i*(2.0*mu*(v_r-v[j][I])-mu*(v[j][I]-v[j][I-1]))
						-0.25*dxdyi*mu*(u[j+1][I]+u[j+1][I-1]-u[j-1][I]-u[j-1][I-1]);
				P_x[j][I]=0.5*dxi*(P[j][I]-P[j][I-1]);
				P_y[j][I]=0.5*dyi*(P[j+1][I]-P[j-1][I]);
			}
			else if(j==1)	//bottom boundary
			{
				D_x[1][i]=2.0*dx2i*(mu*(u[1][i+1]-u[1][i])-mu*(u[1][i]-u[1][i-1]))+dy2i*(mu*(u[2][i]-u[1][i])-2.0*mu*(u[1][i]-u_b))
						+0.25*dxdyi*mu*(v[1][i+1]+v[2][i+1]-v[1][i-1]-v[2][i-1]);
				D_y[1][i]=2.0*dy2i*mu*(v[2][i]-v[1][i])+dx2i*(mu*(v[1][i+1]-v[1][i])-mu*(v[1][i]-v[1][i-1]))
						+dxdyi*(mu*(0.25*(u[1][i]+u[1][i+1]+u[2][i]+u[2][i+1])-u_b)-mu*(0.25*(u[1][i]+u[1][i-1]+u[2][i]+u[2][i-1])-u_b));
				P_x[1][i]=0.5*dxi*(P[1][i+1]-P[1][i-1]);
				P_y[1][i]=0.5*dyi*(P[2][i]-P[1][i]);
			}
			else if(j==J)	//top boundary
			{
				D_x[J][i]=2.0*dx2i*(mu*(u[J][i+1]-u[J][i])-mu*(u[J][i]-u[J][i-1]))+dy2i*(2.0*mu*(u_t-u[J][i])-mu*(u[J][i]-u[J-1][i]))
						-0.25*dxdyi*mu*(v[J][i+1]+v[J-1][i+1]-v[J][i-1]-v[J-1][i-1]);
				D_y[J][i]=-2.0*dy2i*mu*(v[J][i]-v[J-1][i])+dx2i*(mu*(v[J][i+1]-v[J][i])-mu*(v[J][i]-v[J][i-1]))
						+dxdyi*(mu*(u_t-0.25*(u[J][i]+u[J-1][i]+u[J][i+1]+u[J-1][i+1]))-mu*(u_t-0.25*(u[J][i]+u[J-1][i]+u[J][i-1]+u[J-1][i-1])));
				P_x[J][i]=0.5*dxi*(P[J][i+1]-P[J][i-1]);
				P_y[J][i]=0.5*dyi*(P[J][i]-P[J-1][i]);
			}
			else	//inner domain
			{
				D_x[j][i]=2.0*dx2i*(mu*(u[j][i+1]-u[j][i])-mu*(u[j][i]-u[j][i-1]))+dy2i*(mu*(u[j+1][i]-u[j][i])-mu*(u[j][i]-u[j-1][i]))
						+0.25*dxdyi*(mu*(v[j][i+1]+v[j+1][i+1]-v[j][i-1]-v[j+1][i-1])-mu*(v[j][i+1]+v[j-1][i+1]-v[j][i-1]-v[j-1][i-1]));
				D_y[j][i]=dx2i*(mu*(v[j][i+1]-v[j][i])-mu*(v[j][i]-v[j][i-1]))+2.0*dy2i*(mu*(v[j+1][i]-v[j][i])-mu*(v[j][i]-v[j-1][i]))
						+0.25*dxdyi*(mu*(u[j+1][i+1]+u[j+1][i]-u[j-1][i+1]-u[j-1][i])-mu*(u[j+1][i-1]+u[j+1][i]-u[j-1][i]-u[j-1][i-1]));
				P_x[j][i]=0.5*dxi*(P[j][i+1]-P[j][i-1]);
				P_y[j][i]=0.5*dyi*(P[j+1][i]-P[j-1][i]);
			}
		}
	}
}
void NS::advection()	//QUICK scheme is used
{
	for(int j=1;j<J;j++)	//EW and NS face traversal
	{
		for(int i=1;i<I;i++)
		{
			if((i>1)&&(i<I-1))	//QUICK scheme for EW faces
			{
				u_adv_EW[j][i]=(u_EW[j][i]>0.0) ? (0.75*u[j][i]+0.375*u[j][i+1]-0.125*u[j][i-1]) : (0.75*u[j][i+1]+0.375*u[j][i]-0.125*u[j][i+2]);
				v_adv_EW[j][i]=(u_EW[j][i]>0.0) ? (0.75*v[j][i]+0.375*v[j][i+1]-0.125*v[j][i-1]) : (0.75*v[j][i+1]+0.375*v[j][i]-0.125*v[j][i+2]);
			}
			else	//FOU scheme for EW faces
			{
				u_adv_EW[j][i]=(u_EW[j][i]>0.0) ? u[j][i] : u[j][i+1];
				v_adv_EW[j][i]=(u_EW[j][i]>0.0) ? v[j][i] : v[j][i+1];
			}
			if((j>1)&&(j<J-1))	//QUICK scheme for NS faces
			{
				u_adv_NS[j][i]=(v_NS[j][i]>0.0) ? (0.75*u[j][i]+0.375*u[j+1][i]-0.125*u[j-1][i]) : (0.75*u[j+1][i]+0.375*u[j][i]-0.125*u[j+2][i]);
				v_adv_NS[j][i]=(v_NS[j][i]>0.0) ? (0.75*v[j][i]+0.375*v[j+1][i]-0.125*v[j-1][i]) : (0.75*v[j+1][i]+0.375*v[j][i]-0.125*v[j+2][i]);
			}
			else	//FOU scheme for NS faces
			{
				u_adv_NS[j][i]=(v_NS[j][i]>0.0) ? u[j][i] : u[j+1][i];
				v_adv_NS[j][i]=(v_NS[j][i]>0.0) ? v[j][i] : v[j+1][i];
			}
		}
	}
	for(int j=1;j<=J;j++)	//calculate advection value
	{
		for(int i=1;i<=I;i++)
		{
			if(COUNT>=1)	//updating the previous advection values for Adams-Bashforth scheme
			{
				A_x_prev[j][i]=A_x[j][i];
				A_y_prev[j][i]=A_y[j][i];
			}
			A_x[j][i]=-rho*((u_EW[j][i]*u_adv_EW[j][i]-u_EW[j][i-1]*u_adv_EW[j][i-1])/dx+(v_NS[j][i]*u_adv_NS[j][i]-v_NS[j-1][i]*u_adv_NS[j-1][i])/dy);
			A_y[j][i]=-rho*((u_EW[j][i]*v_adv_EW[j][i]-u_EW[j][i-1]*v_adv_EW[j][i-1])/dx+(v_NS[j][i]*v_adv_NS[j][i]-v_NS[j-1][i]*v_adv_NS[j-1][i])/dy);
		}
	}
}
void NS::x_mom()
{
	int cnt,count=0,N,NNZ;
	double temp=0.0,cc;
	N=I*J;	//order of the pentadiagonal matrix
	NNZ=12+8*(I-2)+8*(J-2)+5*(I-2)*(J-2);	//no of nonzero elements in the sparse pentadiagonal matrix
	for(int j=1;j<=J;j++)	//initialization
		for(int i=1;i<=I;i++)
			X[(j-1)*I+i]=0.0;
	do	//convergence loop
	{
		cnt=1;	//initialization
		for(int j=1;j<=J;j++)
		{
			for(int i=1;i<=I;i++)
			{
				if(COUNT>1) b[(j-1)*I+i]=rho*u[j][i]+0.5*dt*(D_x[j][i]+3.0*A_x[j][i]-A_x_prev[j][i])-dt*P_x[j][i];	//source term using 2nd order Adams-Bashforth
				else b[(j-1)*I+i]=rho*u[j][i]+dt*(0.5*D_x[j][i]+A_x[j][i]-P_x[j][i]);	//source term using 1st order advection
				if((i==1)&&(j==1))	//bottom left corner cell
				{
					Bm=k1x*mu; Cm=k2y*mu;
					b[(j-1)*I+i]+=kt*mu*(vs[1][1]+vs[1][2]+vs[2][1]+vs[2][2]-4.0*v_l)+k1y*mu*u_b;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Bm+Cm+k1y*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==1)&&(j>1)&&(j<J))	//left boundary
				{
					Am=k2y*mu; Cm=k1x*mu; Dm=k2y*mu;
					b[(j-1)*I+i]+=kt*(mu*(vs[j+1][1]+vs[j+1][2]+vs[j][1]+vs[j][2]-4.0*v_l)-mu*(vs[j][1]+vs[j][2]+vs[j-1][1]+vs[j-1][2]-4.0*v_l));
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Dm+Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==1)&&(j==J))	//top left corner cell
				{
					Am=k2y*mu; Cm=k1x*mu;
					b[(j-1)*I+i]+=-kt*mu*(vs[J][1]+vs[J][2]+vs[J-1][1]+vs[J-1][2]-4.0*v_l)+k1y*mu*u_t;
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Cm+Am+k1y*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==J)&&(i>1)&&(i<I))	//top boundary
				{
					Bm=k1x*mu; Am=k2y*mu; Dm=k1x*mu;
					b[(j-1)*I+i]+=-kt*mu*(vs[J][i+1]+vs[J-1][i+1]-vs[J][i-1]-vs[J-1][i-1])+k1y*mu*u_t;
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Dm+Bm+k1y*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==J)&&(i==I))	//top right corner cell
				{
					Am=k2y*mu; Bm=k1x*mu;
					b[(j-1)*I+i]+=-kt*mu*(4.0*v_r-vs[J][I]-vs[J][I-1]-vs[J-1][I]-vs[J-1][I-1])+k1y*mu*u_t;
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Bm+k1y*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==I)&&(j>1)&&(j<J))	//right boundary
				{
					Am=k2y*mu; Bm=k1x*mu; Dm=k2y*mu;
					b[(j-1)*I+i]+=kt*(mu*(4.0*v_r-vs[j][I]-vs[j][I-1]-vs[j+1][I]-vs[j+1][I-1])-mu*(4.0*v_r-vs[j][I]-vs[j][I-1]-vs[j-1][I]-vs[j-1][I-1]));
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Bm+Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==I)&&(j==1))	//bottom right corner cell
				{
					Am=k1x*mu; Cm=k2y*mu;
					b[(j-1)*I+i]+=kt*mu*(4.0*v_r-vs[1][I]-vs[1][I-1]-vs[2][I]-vs[2][I-1])+k1y*mu*u_b;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Cm+k1y*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==1)&&(i>1)&&(i<I))	//bottom boundary
				{
					Am=k1x*mu; Cm=k1x*mu; Dm=k2y*mu;
					b[(j-1)*I+i]+=kt*mu*(vs[1][i+1]+vs[2][i+1]-vs[1][i-1]-vs[2][i-1])+k1y*mu*u_b;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Dm+Cm+k1y*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else	//inside domain
				{
					Am=k2y*mu; Bm=k1x*mu; Dm=k1x*mu; Em=k2y*mu;
					b[(j-1)*I+i]+=kt*(mu*(vs[j][i+1]+vs[j+1][i+1]-vs[j][i-1]-vs[j+1][i-1])-mu*(vs[j][i+1]+vs[j-1][i+1]-vs[j][i-1]-vs[j-1][i-1]));
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Bm+Dm+Em;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Em;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				r[(j-1)*I+i]=b[(j-1)*I+i]-temp;	//step 1 of GCR algorithm
				temp=0.0;	//reinitialization
				p[0][(j-1)*I+i]=r[(j-1)*I+i];	//step 2 of the GCR algorithm
				APj[0][(j-1)*I+i]=0.0;	//initialization
			}
		}
		gcr(N,NNZ);
		for(int j=1;j<=J;j++)	//updation of the calculated Us
			for(int i=1;i<=I;i++)
				us[j][i]=X[(j-1)*I+i];
		cc=0.0;	//reinitialization
		for(int j=1;j<=J;j++)	//residual calculation
		{
			for(int i=1;i<=I;i++)
			{
				if((i==1)&&(j==1))	//bottom left corner cell
				{
					Bm=k1x*mu; Cm=k2y*mu;
					Am=rho+Bm+Cm+k1y*mu;
					cc+=pow((Am*us[1][1]-Bm*us[1][2]-Cm*us[2][1]-b[(j-1)*I+i]),2.0);
				}
				else if((i==1)&&(j>1)&&(j<J))	//left boundary
				{
					Am=k2y*mu; Cm=k1x*mu; Dm=k2y*mu;
					Bm=rho+Am+Dm+Cm;
					cc+=pow((-Am*us[j-1][1]+Bm*us[j][1]-Cm*us[j][2]-Dm*us[j+1][1]-b[(j-1)*I+i]),2.0);
				}
				else if((i==1)&&(j==J))	//top left corner point
				{
					Am=k2y*mu; Cm=k1x*mu;
					Bm=rho+Cm+Am+k1y*mu;
					cc+=pow((-Am*us[J-1][1]+Bm*us[J][1]-Cm*us[J][2]-b[(j-1)*I+i]),2.0);
				}
				else if((j==J)&&(i>1)&&(i<I))	//top boundary
				{
					Bm=k1x*mu; Am=k2y*mu; Dm=k1x*mu;
					Cm=rho+Am+Dm+Bm+k1y*mu;
					cc+=pow((-Am*us[J-1][i]-Bm*us[J][i-1]+Cm*us[J][i]-Dm*us[J][i+1]-b[(j-1)*I+i]),2.0);
				}
				else if((i==I)&&(j==J))	//top right corner cell
				{
					Am=k2y*mu; Bm=k1x*mu;
					Cm=rho+Am+Bm+k1y*mu;
					cc+=pow((-Am*us[J-1][I]-Bm*us[J][I-1]+Cm*us[J][I]-b[(j-1)*I+i]),2.0);
				}
				else if((i==I)&&(j>1)&&(j<J))	//right boundary
				{
					Am=k2y*mu; Bm=k1x*mu; Dm=k2y*mu;
					Cm=rho+Am+Bm+Dm;
					cc+=pow((-Am*us[j-1][I]-Bm*us[j][I-1]+Cm*us[j][I]-Dm*us[j+1][I]-b[(j-1)*I+i]),2.0);
				}
				else if((i==I)&&(j==1))	//bottom right corner cell
				{
					Am=k1x*mu; Cm=k2y*mu;
					Bm=rho+Am+Cm+k1y*mu;
					cc+=pow((-Am*us[1][I-1]+Bm*us[1][I]-Cm*us[2][I]-b[(j-1)*I+i]),2.0);
				}
				else if((j==1)&&(i>1)&&(i<I))	//bottom boundary
				{
					Am=k1x*mu; Cm=k1x*mu; Dm=k2y*mu;
					Bm=rho+Am+Dm+Cm+k1y*mu;
					cc+=pow((-Am*us[1][i-1]+Bm*us[1][i]-Cm*us[1][i+1]-Dm*us[2][i]-b[(j-1)*I+i]),2.0);
				}
				else	//inner domain
				{
					Am=k2y*mu; Bm=k1x*mu; Dm=k1x*mu; Em=k2y*mu;
					Cm=rho+Am+Bm+Dm+Em;
					cc+=pow((-Am*us[j-1][i]-Bm*us[j][i-1]+Cm*us[j][i]-Dm*us[j][i+1]-Em*us[j+1][i]-b[(j-1)*I+i]),2.0);
				}
			}
		}
		cc=sqrt(cc);
		count++;
		//cout<<"xmom = "<<cc<<endl;
	}
	while(cc>=1e-5);
}
void NS::y_mom()
{
	int cnt,count=0,N,NNZ;
	double temp=0.0,cc;
	N=I*J;	//order of the pentadiagonal matrix
	NNZ=12+8*(I-2)+8*(J-2)+5*(I-2)*(J-2);	//no of nonzero elements in the sparse pentadiagonal matrix
	for(int j=1;j<=J;j++)	//initialization
		for(int i=1;i<=I;i++)
			X[(j-1)*I+i]=0.0;
	do	//convergence loop
	{
		cnt=1;	//initialization
		for(int j=1;j<=J;j++)
		{
			for(int i=1;i<=I;i++)
			{
				if(COUNT>1) b[(j-1)*I+i]=rho*v[j][i]+0.5*dt*(D_y[j][i]+3.0*A_y[j][i]-A_y_prev[j][i])-dt*P_y[j][i];	//source terms using 2nd order Adams-Bashforth
				else b[(j-1)*I+i]=rho*v[j][i]+dt*(0.5*D_y[j][i]+A_y[j][i]-P_y[j][i]);	//source term using 1st order advection
				if((i==1)&&(j==1))	//bottom left corner cell
				{
					Bm=k2x*mu; Cm=k1y*mu;
					b[(j-1)*I+i]+=kt*mu*(us[1][1]+us[2][1]+us[1][2]+us[2][2]-4.0*u_b)+k1x*mu*v_l;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Bm+Cm+k1x*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==1)&&(j>1)&&(j<J))	//left boundary
				{
					Am=k1y*mu; Cm=k2x*mu; Dm=k1y*mu;
					b[(j-1)*I+i]+=kt*mu*(us[j+1][1]+us[j+1][2]-us[j-1][1]-us[j-1][2])+k1x*mu*v_l;
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Dm+Cm+k1x*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==1)&&(j==J))	//top left corner cell
				{
					Am=k1y*mu; Cm=k2x*mu;
					b[(j-1)*I+i]+=kt*mu*(4.0*u_t-us[J][1]-us[J][2]-us[J-1][1]-us[J-1][2])+k1x*mu*v_l;
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Cm+k1x*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==J)&&(i>1)&&(i<I))	//top boundary
				{
					Am=k1y*mu; Bm=k2x*mu; Dm=k2x*mu;
					b[(j-1)*I+i]+=kt*(mu*(4.0*u_t-us[J][i]-us[J-1][i]-us[J][i+1]-us[J-1][i+1])-mu*(4.0*u_t-us[J][i]-us[J-1][i]-us[J][i-1]-us[J-1][i-1]));
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Bm+Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==J)&&(i==I))	//top right corner cell
				{
					Am=k1y*mu; Bm=k2x*mu;
					b[(j-1)*I+i]+=-kt*mu*(4.0*u_t-us[J][I]-us[J][I-1]-us[J-1][I]-us[J-1][I-1])+k1x*mu*v_r;
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Bm+k1x*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==I)&&(j>1)&&(j<J))	//right boundary
				{
					Am=k1y*mu; Bm=k2x*mu; Dm=k1y*mu;
					b[(j-1)*I+i]+=-kt*mu*(us[j+1][I]+us[j+1][I-1]-us[j-1][I]-us[j-1][I-1])+k1x*mu*v_r;
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Bm+Dm+k1x*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==I)&&(j==1))	//bottom right corner cell
				{
					Am=k2x*mu; Cm=k1y*mu;
					b[(j-1)*I+i]+=-kt*mu*(us[1][I]+us[1][I-1]+us[2][I]+us[2][I-1]-4.0*u_b)+k1x*mu*v_r;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Cm+k1x*mu;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==1)&&(i>1)&&(i<I))	//bottom boundary
				{
					Am=k2x*mu; Cm=k2x*mu; Dm=k1y*mu;
					b[(j-1)*I+i]+=kt*(mu*(us[1][i]+us[1][i+1]+us[2][i]+us[2][i+1]-4.0*u_b)-mu*(us[1][i]+us[1][i-1]+us[2][i]+us[2][i-1]-4.0*u_b));
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Cm+Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Cm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else	//inside domain
				{
					Am=k1y*mu; Bm=k2x*mu; Dm=k2x*mu; Em=k1y*mu;
					b[(j-1)*I+i]+=kt*(mu*(us[j+1][i+1]+us[j+1][i]-us[j-1][i+1]-us[j-1][i])-mu*(us[j+1][i-1]+us[j+1][i]-us[j-1][i]-us[j-1][i-1]));
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=-Am;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=-Bm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=rho+Am+Bm+Dm+Em;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=-Dm;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=-Em;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				r[(j-1)*I+i]=b[(j-1)*I+i]-temp;	//step 1 of GCR algorithm
				temp=0.0;	//reinitialization
				p[0][(j-1)*I+i]=r[(j-1)*I+i];	//step 2 of the GCR algorithm
				APj[0][(j-1)*I+i]=0.0;	//initialization
			}
		}
		gcr(N,NNZ);
		for(int j=1;j<=J;j++)	//updation of the calculated Us
			for(int i=1;i<=I;i++)
				vs[j][i]=X[(j-1)*I+i];
		cc=0.0;	//reinitialization
		for(int j=1;j<=J;j++)	//residual calculation
		{
			for(int i=1;i<=I;i++)
			{
				if((i==1)&&(j==1))	//bottom left corner cell
				{
					Bm=k2x*mu; Cm=k1y*mu;
					Am=rho+Bm+Cm+k1x*mu;
					cc+=pow((Am*vs[1][1]-Bm*vs[1][2]-Cm*vs[2][1]-b[(j-1)*I+i]),2.0);
				}
				else if((i==1)&&(j>1)&&(j<J))	//left boundary
				{
					Am=k1y*mu; Cm=k2x*mu; Dm=k1y*mu;
					Bm=rho+Am+Dm+Cm+k1x*mu;
					cc+=pow((-Am*vs[j-1][1]+Bm*vs[j][1]-Cm*vs[j][2]-Dm*vs[j+1][1]-b[(j-1)*I+i]),2.0);
				}
				else if((i==1)&&(j==J))	//top left corner point
				{
					Am=k1y*mu; Cm=k2x*mu;
					Bm=rho+Am+Cm+k1x*mu;
					cc+=pow((-Am*vs[J-1][1]+Bm*vs[J][1]-Cm*vs[J][2]-b[(j-1)*I+i]),2.0);
				}
				else if((j==J)&&(i>1)&&(i<I))	//top boundary
				{
					Am=k1y*mu; Bm=k2x*mu; Dm=k2x*mu;
					Cm=rho+Am+Bm+Dm;
					cc+=pow((-Am*vs[J-1][i]-Bm*vs[J][i-1]+Cm*vs[J][i]-Dm*vs[J][i+1]-b[(j-1)*I+i]),2.0);
				}
				else if((i==I)&&(j==J))	//top right corner cell
				{
					Am=k1y*mu; Bm=k2x*mu;
					Cm=rho+Am+Bm+k1x*mu;
					cc+=pow((-Am*vs[J-1][I]-Bm*vs[J][I-1]+Cm*vs[J][I]-b[(j-1)*I+i]),2.0);
				}
				else if((i==I)&&(j>1)&&(j<J))	//right boundary
				{
					Am=k1y*mu; Bm=k2x*mu; Dm=k1y*mu;
					Cm=rho+Am+Bm+Dm+k1x*mu;
					cc+=pow((-Am*vs[j-1][I]-Bm*vs[j][I-1]+Cm*vs[j][I]-Dm*vs[j+1][I]-b[(j-1)*I+i]),2.0);
				}
				else if((i==I)&&(j==1))	//bottom right corner cell
				{
					Am=k2x*mu; Cm=k1y*mu;
					Bm=rho+Am+Cm+k1x*mu;
					cc+=pow((-Am*vs[1][I-1]+Bm*vs[1][I]-Cm*vs[2][I]-b[(j-1)*I+i]),2.0);
				}
				else if((j==1)&&(i>1)&&(i<I))	//bottom boundary
				{
					Am=k2x*mu; Cm=k2x*mu; Dm=k1y*mu;
					Bm=rho+Am+Cm+Dm;
					cc+=pow((-Am*vs[1][i-1]+Bm*vs[1][i]-Cm*vs[1][i+1]-Dm*vs[2][i]-b[(j-1)*I+i]),2.0);
				}
				else	//inner domain
				{
					Am=k1y*mu; Bm=k2x*mu; Dm=k2x*mu; Em=k1y*mu;
					Cm=rho+Am+Bm+Dm+Em;
					cc+=pow((-Am*vs[j-1][i]-Bm*vs[j][i-1]+Cm*vs[j][i]-Dm*vs[j][i+1]-Em*vs[j+1][i]-b[(j-1)*I+i]),2.0);
				}
			}
		}
		cc=sqrt(cc);
		count++;
		//cout<<"ymom = "<<cc<<endl;
	}
	while(cc>=1e-5);
}
void NS::mom_solve()
{
	int count=0;
	double Sx,Sy;	//source term for x and y momentum equations
	double cc_x,cc_y;	//x momentum and y momentum residuals
	/*for(int j=1;j<=J;j++)	//initialization of the fractional-step velocity field
	{
		for(int i=1;i<=I;i++)
		{
			us[j][i]=0.0; vs[j][i]=0.0;
		}
	}*/
	do	//convergence loop
	{
		x_mom(); y_mom();
		cc_x=0.0; cc_y=0.0;	//reinitialization
		for(int j=1;j<=J;j++)	//residual calculation
		{
			for(int i=1;i<=I;i++)
			{
				if(COUNT>1)	//source terms using 2nd order Adams-Bashforth
				{
					Sx=rho*u[j][i]+0.5*dt*(D_x[j][i]+3.0*A_x[j][i]-A_x_prev[j][i])-dt*P_x[j][i];
					Sy=rho*v[j][i]+0.5*dt*(D_y[j][i]+3.0*A_y[j][i]-A_y_prev[j][i])-dt*P_y[j][i];
				}
				else	//source terms using 1st order advection
				{
					Sx=rho*u[j][i]+dt*(0.5*D_x[j][i]+A_x[j][i]-P_x[j][i]);
					Sy=rho*v[j][i]+dt*(0.5*D_y[j][i]+A_y[j][i]-P_y[j][i]);
				}
				if((i==1)&&(j==1))	//bottom left corner cell
				{
					Bm=k1x*mu; Cm=k2y*mu;
					Am=rho+Bm+Cm+k1y*mu;
					Sx+=kt*mu*(vs[1][1]+vs[1][2]+vs[2][1]+vs[2][2]-4.0*v_l)+k1y*mu*u_b;
					cc_x+=pow((Am*us[1][1]-Bm*us[1][2]-Cm*us[2][1]-Sx),2.0);

					Bm=k2x*mu; Cm=k1y*mu;
					Am=rho+Bm+Cm+k1x*mu;
					Sy+=kt*mu*(us[1][1]+us[2][1]+us[1][2]+us[2][2]-4.0*u_b)+k1x*mu*v_l;
					cc_y+=pow((Am*vs[1][1]-Bm*vs[1][2]-Cm*vs[2][1]-Sy),2.0);
				}
				else if((i==1)&&(j>1)&&(j<J))	//left boundary
				{
					Am=k2y*mu; Cm=k1x*mu; Dm=k2y*mu;
					Bm=rho+Am+Dm+Cm;
					Sx+=kt*(mu*(vs[j+1][1]+vs[j+1][2]+vs[j][1]+vs[j][2]-4.0*v_l)-mu*(vs[j][1]+vs[j][2]+vs[j-1][1]+vs[j-1][2]-4.0*v_l));
					cc_x+=pow((-Am*us[j-1][1]+Bm*us[j][1]-Cm*us[j][2]-Dm*us[j+1][1]-Sx),2.0);

					Am=k1y*mu; Cm=k2x*mu; Dm=k1y*mu;
					Bm=rho+Am+Dm+Cm+k1x*mu;
					Sy+=kt*mu*(us[j+1][1]+us[j+1][2]-us[j-1][1]-us[j-1][2])+k1x*mu*v_l;
					cc_y+=pow((-Am*vs[j-1][1]+Bm*vs[j][1]-Cm*vs[j][2]-Dm*vs[j+1][1]-Sy),2.0);
				}
				else if((i==1)&&(j==J))	//top left corner point
				{
					Am=k2y*mu; Cm=k1x*mu;
					Bm=rho+Cm+Am+k1y*mu;
					Sx+=-kt*mu*(vs[J][1]+vs[J][2]+vs[J-1][1]+vs[J-1][2]-4.0*v_l)+k1y*mu*u_t;
					cc_x+=pow((-Am*us[J-1][1]+Bm*us[J][1]-Cm*us[J][2]-Sx),2.0);

					Am=k1y*mu; Cm=k2x*mu;
					Bm=rho+Am+Cm+k1x*mu;
					Sy+=kt*mu*(4.0*u_t-us[J][1]-us[J][2]-us[J-1][1]-us[J-1][2])+k1x*mu*v_l;
					cc_y+=pow((-Am*vs[J-1][1]+Bm*vs[J][1]-Cm*vs[J][2]-Sy),2.0);
				}
				else if((j==J)&&(i>1)&&(i<I))	//top boundary
				{
					Bm=k1x*mu; Am=k2y*mu; Dm=k1x*mu;
					Cm=rho+Am+Dm+Bm+k1y*mu;
					Sx+=-kt*mu*(vs[J][i+1]+vs[J-1][i+1]-vs[J][i-1]-vs[J-1][i-1])+k1y*mu*u_t;
					cc_x+=pow((-Am*us[J-1][i]-Bm*us[J][i-1]+Cm*us[J][i]-Dm*us[J][i+1]-Sx),2.0);

					Am=k1y*mu; Bm=k2x*mu; Dm=k2x*mu;
					Cm=rho+Am+Bm+Dm;
					Sy+=kt*(mu*(4.0*u_t-us[J][i]-us[J-1][i]-us[J][i+1]-us[J-1][i+1])-mu*(4.0*u_t-us[J][i]-us[J-1][i]-us[J][i-1]-us[J-1][i-1]));
					cc_y+=pow((-Am*vs[J-1][i]-Bm*vs[J][i-1]+Cm*vs[J][i]-Dm*vs[J][i+1]-Sy),2.0);
				}
				else if((i==I)&&(j==J))	//top right corner cell
				{
					Am=k2y*mu; Bm=k1x*mu;
					Cm=rho+Am+Bm+k1y*mu;
					Sx+=-kt*mu*(4.0*v_r-vs[J][I]-vs[J][I-1]-vs[J-1][I]-vs[J-1][I-1])+k1y*mu*u_t;
					cc_x+=pow((-Am*us[J-1][I]-Bm*us[J][I-1]+Cm*us[J][I]-Sx),2.0);

					Am=k1y*mu; Bm=k2x*mu;
					Cm=rho+Am+Bm+k1x*mu;
					Sy+=-kt*mu*(4.0*u_t-us[J][I]-us[J][I-1]-us[J-1][I]-us[J-1][I-1])+k1x*mu*v_r;
					cc_y+=pow((-Am*vs[J-1][I]-Bm*vs[J][I-1]+Cm*vs[J][I]-Sy),2.0);
				}
				else if((i==I)&&(j>1)&&(j<J))	//right boundary
				{
					Am=k2y*mu; Bm=k1x*mu; Dm=k2y*mu;
					Cm=rho+Am+Bm+Dm;
					Sx+=kt*(mu*(4.0*v_r-vs[j][I]-vs[j][I-1]-vs[j+1][I]-vs[j+1][I-1])-mu*(4.0*v_r-vs[j][I]-vs[j][I-1]-vs[j-1][I]-vs[j-1][I-1]));
					cc_x+=pow((-Am*us[j-1][I]-Bm*us[j][I-1]+Cm*us[j][I]-Dm*us[j+1][I]-Sx),2.0);

					Am=k1y*mu; Bm=k2x*mu; Dm=k1y*mu;
					Cm=rho+Am+Bm+Dm+k1x*mu;
					Sy+=-kt*mu*(us[j+1][I]+us[j+1][I-1]-us[j-1][I]-us[j-1][I-1])+k1x*mu*v_r;
					cc_y+=pow((-Am*vs[j-1][I]-Bm*vs[j][I-1]+Cm*vs[j][I]-Dm*vs[j+1][I]-Sy),2.0);
				}
				else if((i==I)&&(j==1))	//bottom right corner cell
				{
					Am=k1x*mu; Cm=k2y*mu;
					Bm=rho+Am+Cm+k1y*mu;
					Sx+=kt*mu*(4.0*v_r-vs[1][I]-vs[1][I-1]-vs[2][I]-vs[2][I-1])+k1y*mu*u_b;
					cc_x+=pow((-Am*us[1][I-1]+Bm*us[1][I]-Cm*us[2][I]-Sx),2.0);

					Am=k2x*mu; Cm=k1y*mu;
					Bm=rho+Am+Cm+k1x*mu;
					Sy+=-kt*mu*(us[1][I]+us[1][I-1]+us[2][I]+us[2][I-1]-4.0*u_b)+k1x*mu*v_r;
					cc_y+=pow((-Am*vs[1][I-1]+Bm*vs[1][I]-Cm*vs[2][I]-Sy),2.0);
				}
				else if((j==1)&&(i>1)&&(i<I))	//bottom boundary
				{
					Am=k1x*mu; Cm=k1x*mu; Dm=k2y*mu;
					Bm=rho+Am+Dm+Cm+k1y*mu;
					Sx+=kt*mu*(vs[1][i+1]+vs[2][i+1]-vs[1][i-1]-vs[2][i-1])+k1y*mu*u_b;
					cc_x+=pow((-Am*us[1][i-1]+Bm*us[1][i]-Cm*us[1][i+1]-Dm*us[2][i]-Sx),2.0);

					Am=k2x*mu; Cm=k2x*mu; Dm=k1y*mu;
					Bm=rho+Am+Cm+Dm;
					Sy+=kt*(mu*(us[1][i]+us[1][i+1]+us[2][i]+us[2][i+1]-4.0*u_b)-mu*(us[1][i]+us[1][i-1]+us[2][i]+us[2][i-1]-4.0*u_b));
					cc_y+=pow((-Am*vs[1][i-1]+Bm*vs[1][i]-Cm*vs[1][i+1]-Dm*vs[2][i]-Sy),2.0);
				}
				else	//inner domain
				{
					Am=k2y*mu; Bm=k1x*mu; Dm=k1x*mu; Em=k2y*mu;
					Cm=rho+Am+Bm+Dm+Em;
					Sx+=kt*(mu*(vs[j][i+1]+vs[j+1][i+1]-vs[j][i-1]-vs[j+1][i-1])-mu*(vs[j][i+1]+vs[j-1][i+1]-vs[j][i-1]-vs[j-1][i-1]));
					cc_x+=pow((-Am*us[j-1][i]-Bm*us[j][i-1]+Cm*us[j][i]-Dm*us[j][i+1]-Em*us[j+1][i]-Sx),2.0);

					Am=k1y*mu; Bm=k2x*mu; Dm=k2x*mu; Em=k1y*mu;
					Cm=rho+Am+Bm+Dm+Em;
					Sy+=kt*(mu*(us[j+1][i+1]+us[j+1][i]-us[j-1][i+1]-us[j-1][i])-mu*(us[j+1][i-1]+us[j+1][i]-us[j-1][i]-us[j-1][i-1]));
					cc_y+=pow((-Am*vs[j-1][i]-Bm*vs[j][i-1]+Cm*vs[j][i]-Dm*vs[j][i+1]-Em*vs[j+1][i]-Sy),2.0);
				}
			}
		}
		cc_x=sqrt(cc_x); cc_y=sqrt(cc_y);
		count++;
		cout<<"sol_xmom = "<<cc_x<<endl;
		cout<<"sol_ymom = "<<cc_y<<endl;
	}
	while((cc_x>=1e-5)||(cc_y>=1e-5));
}
void NS::calc_fc()
{
	for(int j=1;j<=J;j++)	//calculation of second predictor velocity
	{
		for(int i=1;i<=I;i++)
		{
			us[j][i]=(rho*us[j][i]+dt*P_x[j][i])/rho;
			vs[j][i]=(rho*vs[j][i]+dt*P_y[j][i])/rho;
		}
	}
	for(int j=1;j<=J;j++)	//calculation of face centered values
	{
		for(int i=1;i<=I;i++)
		{
			if(i<I)
				u_EW[j][i]=0.5*(us[j][i]+us[j][i+1]);
			if(j<J)
				v_NS[j][i]=0.5*(vs[j][i]+vs[j+1][i]);
		}
	}
}
void NS::Press()
{
	int cnt,count=0,N,NNZ;
	double bt=pow((dx/dy),2.0);
	double temp=0.0,cc,Uxx,Uyy,rdx=rho*dx/dt,rdy=bt*rho*dy/dt,rdx2=rho*dx*dx/dt;
	N=I*J;	//order of the pentadiagonal matrix
	NNZ=12+8*(I-2)+8*(J-2)+5*(I-2)*(J-2);	//no of nonzero elements in the sparse pentadiagonal matrix
	for(int j=1;j<=J;j++)	//initialization
		for(int i=1;i<=I;i++)
			X[(j-1)*I+i]=0.0;
	do	//convergence loop
	{
		cnt=1;	//initialization
		for(int j=1;j<=J;j++)
		{
			for(int i=1;i<=I;i++)
			{
				b[(j-1)*I+i]=rdx2*((u_EW[j][i]-u_EW[j][i-1])/dx+(v_NS[j][i]-v_NS[j-1][i])/dy);
				if((i==1)&&(j==1))	//bottom left corner cell
				{
					b[(j-1)*I+i]+=rdx*u_EW[1][0]+rdy*v_NS[0][1];
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(1.0+bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==1)&&(j>1)&&(j<J))	//left boundary
				{
					b[(j-1)*I+i]+=rdx*u_EW[j][0];
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(1.0+2.0*bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==1)&&(j==J))	//top left corner cell
				{
					b[(j-1)*I+i]+=rdx*u_EW[J][0]-rdy*v_NS[J][1];
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(1.0+bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==J)&&(i>1)&&(i<I))	//top boundary
				{
					b[(j-1)*I+i]+=-rdy*v_NS[J][i];
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(2.0+bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==J)&&(i==I))	//top right corner cell
				{
					b[(j-1)*I+i]+=-rdx*u_EW[J][I]-rdy*v_NS[J][I];
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(1.0+bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==I)&&(j>1)&&(j<J))	//right boundary
				{
					b[(j-1)*I+i]+=-rdx*u_EW[j][I];
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(1.0+2.0*bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((i==I)&&(j==1))	//bottom right corner cell
				{
					b[(j-1)*I+i]+=-rdx*u_EW[1][I]+rdy*v_NS[0][I];
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(1.0+bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else if((j==1)&&(i>1)&&(i<I))	//bottom boundary
				{
					b[(j-1)*I+i]+=rdy*v_NS[0][i];
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-(2.0+bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				else	//inside domain
				{
					JA[cnt]=(j-1)*I+i;	//i,j-1 term
					IA[cnt]=(j-2)*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i-1,j
					IA[cnt]=JA[cnt]-1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j term
					IA[cnt]=JA[cnt];
					A[cnt]=-2.0*(1.0+bt);
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i+1,j term
					IA[cnt]=JA[cnt]+1;
					A[cnt]=1.0;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
					JA[cnt]=(j-1)*I+i;	//i,j+1 term
					IA[cnt]=j*I+i;
					A[cnt]=bt;
					temp+=A[cnt]*X[IA[cnt]];	//multiplication of matrix A and X done here
					cnt++;
				}
				r[(j-1)*I+i]=b[(j-1)*I+i]-temp;	//step 1 of GCR algorithm
				temp=0.0;	//reinitialization
				p[0][(j-1)*I+i]=r[(j-1)*I+i];	//step 2 of the GCR algorithm
				APj[0][(j-1)*I+i]=0.0;	//initialization
			}
		}
		gcr(N,NNZ);
		for(int j=1;j<=J;j++)	//updation of the calculated P
			for(int i=1;i<=I;i++)
				P[j][i]=X[(j-1)*I+i];
		cc=0.0;	//reinitialization
		for(int j=1;j<=J;j++)	//residual calculation
		{
			for(int i=1;i<=I;i++)
			{
				if(i==1)	//left boundary
					Uxx=P[j][2]-P[j][1];
				else if(i==I)	//right boundary
					Uxx=-P[j][I]+P[j][I-1];
				else	//inner domain
					Uxx=P[j][i+1]-2.0*P[j][i]+P[j][i-1];
				if(j==1)	//bottom boundary
					Uyy=bt*(P[2][i]-P[1][i]);
				else if(j==J)	//top boundary
					Uyy=bt*(-P[J][i]+P[J-1][i]);
				else	//inner domain
					Uyy=bt*(P[j+1][i]-2.0*P[j][i]+P[j-1][i]);
				cc+=pow((Uxx+Uyy-b[(j-1)*I+i]),2.0);
			}
		}
		cc=sqrt(cc);
		count++;
		//cout<<"press = "<<cc<<endl;
	}
	while(cc>=1e-1);
	cout<<"press = "<<cc<<endl;
}
void NS::update()
{
	double rdx=dt/dx,rdy=dt/dy;
	for(int j=1;j<=J;j++)
	{
		for(int i=1;i<=I;i++)
		{
			if(i<I)
				u_EW[j][i]=(rho*u_EW[j][i]-rdx*(P[j][i+1]-P[j][i]))/rho;
			if(j<J)
				v_NS[j][i]=(rho*v_NS[j][i]-rdy*(P[j+1][i]-P[j][i]))/rho;
			u[j][i]=(rho*us[j][i]-0.5*rdx*(P[j][i+1]-P[j][i-1]))/rho;
			v[j][i]=(rho*vs[j][i]-0.5*rdy*(P[j+1][i]-P[j-1][i]))/rho;
		}
	}
}
void NS::continuity()
{
	double cont=0.0;
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			cont+=(u_EW[j][i]-u_EW[j][i-1])/dx+(v_NS[j][i]-v_NS[j-1][i])/dy;	//inner domain
	cout<<"count = "<<COUNT<<" cont = "<<abs(cont)<<endl;
}
void NS::solve()
{
	diff_gradP(); advection();
	mom_solve(); calc_fc();
	Press(); P_bc();
	update();
	COUNT++;
	if((COUNT%10)==0) continuity();
}
void NS::write_bin(int count)
{
	string fname="NS_inter_"+to_string(count);
	ofstream p_out(fname);
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_out.write((char *) &A_x[j][i],sizeof(A_x[j][i]));
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_out.write((char *) &A_y[j][i],sizeof(A_y[j][i]));
	p_out.close();
	cout<<"NS: INTERMEDIATE FILE OUTPUT SUCCESSFULL"<<endl;
}
void NS::read_bin(string fname)
{
	ifstream p_in(fname);
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_in.read((char *) &A_x[j][i],sizeof(A_x[j][i]));
	for(int j=1;j<=J;j++)
		for(int i=1;i<=I;i++)
			p_in.read((char *) &A_y[j][i],sizeof(A_y[j][i]));
	p_in.close();
	cout<<"NS: SOLUTION INITIALIZED SUCCESSFULLY"<<endl;
}
