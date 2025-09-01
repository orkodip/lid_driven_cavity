//GENERALISED CONJUGATE RESIDUAL METHOD

// NNZ = no of non zero elements in the sparse matrix
// N = size of b and X vector = (M-2)*(N-2)
// (Z-1) = MAXIMUM NUMBER OF ITERATIONS OF THE ALGORITHM

void MBASE::gcr(int N,int NNZ)
{
	int cnt=0,prev_row=1;

	double alpha=0.0, RjAPj=0.0, temp=0.0, res=0.0;

	APj2[0]=0.0;	//initialization
	for (int j=1;j<=NNZ;j++)
	{
		if (prev_row!=JA[j])
		{
			RjAPj+=r[prev_row]*APj[0][prev_row];
			APj2[0]+=APj[0][prev_row]*APj[0][prev_row];
		}
		APj[0][JA[j]]+=A[j]*p[0][IA[j]];
		prev_row=JA[j];
	}
	RjAPj+=r[prev_row]*APj[0][prev_row];
	APj2[0]+=APj[0][prev_row]*APj[0][prev_row];
	prev_row=1;	//variable re-initialization

	do
	{
		res=0.0;	//residual reinitialization
		if(abs(APj2[cnt])<=1e-20) break;	//fail-safe criteria
		else
			alpha=RjAPj/APj2[cnt];	//step A

		RjAPj=0.0;	//re-initialization

		for (int i=1;i<=N;i++)
		{
			X[i]+=alpha*p[cnt][i];	//step B
			r[i]-=alpha*APj[cnt][i];	//step C
			//res+=abs(r[i]);
			res+=abs(alpha*p[cnt][i]);
		}

		for (int j=1;j<=NNZ;j++)
		{
			if (prev_row!=JA[j])
			{
				for (int B=0;B<=cnt;B++)
					ARj1APi[B]+=ARj1[prev_row]*APj[B][prev_row];	//last row not done here
			}
			ARj1[JA[j]]+=A[j]*r[IA[j]];
			prev_row=JA[j];
		}

		APj2[cnt+1]=0.0;	//initializaion

		for (int B=0;B<=cnt;B++)
		{
			ARj1APi[B]+=ARj1[prev_row]*APj[B][prev_row];	//calculation is completed here

			beta[B] = -ARj1APi[B]/APj2[B];		//STEP D correct

			ARj1APi[B]=0.0;	//re-initialization

			for (int i=1;i<=N;i++)
			{
				BP[i]+=beta[B]*p[B][i];
				BAP[i]+=beta[B]*APj[B][i];

				if (B==cnt)
				{
					p[cnt+1][i]=r[i]+BP[i];		//STEP E
					APj[cnt+1][i]=ARj1[i]+BAP[i];	//STEP F

					ARj1[i]=0.0;	//re-initialization

					BP[i]=0.0; BAP[i]=0.0;	//re-initialization

					RjAPj+=r[i]*APj[cnt+1][i];
					APj2[cnt+1]+=APj[cnt+1][i]*APj[cnt+1][i];
				}
			}
		}
		prev_row=1;	//variable re-initialization
		cnt++;
			//cout<<"\nGCR: res="<<res<<endl;
	}
	while ((res > 1e-6) && (cnt < Z-1));
		//cout<<"\nGCR: res="<<res<<endl;
		//cout<<"\nGCR: NO OF ITERATIONS = "<<cnt<<endl<<endl;
}
