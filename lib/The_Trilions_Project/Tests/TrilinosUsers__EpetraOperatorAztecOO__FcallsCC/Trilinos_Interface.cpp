//#define Debug_Level_1


#define Trilinos_Interface  trilinos_interface_




#include "Epetra_ConfigDefs.h"
#ifdef HAVE_MPI
#include "mpi.h"
#include "Epetra_MpiComm.h"
#else
#include "Epetra_SerialComm.h"
#endif

#include "Epetra_Map.h"
#include "Epetra_Vector.h"
#include "Epetra_CrsMatrix.h"
#include "Epetra_MultiVector.h"
#include "Epetra_Operator.h"
#include "Epetra_Import.h"

#include "AztecOO.h"





              


int            var1;
int           *var2;      //[]
double        *var3;      //[]
int            var4;
double         var5;
int            var6;











// auxiliary function to local an index in an integer vector

int find( int key, int vector[], int Length ) 
{
  for( int i=0 ; i<Length ; ++i ) {
    if( vector[i] == key ) return i;
  }
  return -1;
}





  /******************************************************************
   ** MyTestLinear Operator  ( Epetra_Operator )
   ** 
   ******************************************************************/

// NOTE: Will not work with IndexBase != 0
class MyTestLinearOperator : public Epetra_Operator 
{

public:
  
  // constructor
  MyTestLinearOperator( double MyMainDiag,
                        const Epetra_Map & Map) :
    Map_( Map ),
    MyMainDiag_(MyMainDiag)
  {}
  ////{
    // build the importer
    // Each local node will need the node+1 and node-1
    // (except for global node 0 and global node NumGlobalElemenets-1
    ////NumMyElements_ = Map_.NumMyElements();
    ////NumGlobalElements_ = Map_.NumGlobalElements();
    /////int* MyGlobalElements = new int[NumMyElements_];
    ////Map_.MyGlobalElements(MyGlobalElements);



/*
    // count the nodes required from other processors
    // (this will be an upper bound of the # of required nodes
    // because I may count twice an external node)
    int count=0;
    for( int i=0 ; i<NumMyElements_ ; ++i ) {
      int globalIndex = MyGlobalElements[i];
      // no -1 node for the first node of the grid
      if( globalIndex>0 )
	if( Map.LID(globalIndex-1) == -1 ) ++count;
      // now +1 node for the last node of the grid
      if( globalIndex<NumGlobalElements_-1 )
	if( Map.LID(globalIndex+1) == -1 ) ++count;
      ++count;
    }

    // now allocate space for local nodes and external nodes
    // (an external node is a node required for the matrix-vector
    // product, but owned by another process)
    int Length = count;
    int* ListOfNodes = new int[Length];

    count=0;
    for( int i=0 ; i<NumMyElements_ ; ++i ) {
      int globalIndex = MyGlobalElements[i];
      // no -1 node for the first node of the grid
      if( globalIndex>0 ) {
	if( Map.LID(globalIndex-1) == -1 )
	  if( find( globalIndex-1, ListOfNodes, Length) == -1 ) {
	    ListOfNodes[count] = globalIndex-1;
	    ++count;
	  }
      }
      // now +1 node for the last node of the grid
      if( globalIndex<NumGlobalElements_-1 ) {
	if( Map.LID(globalIndex+1) == -1 ) {
	  if( find( globalIndex+1, ListOfNodes, Length) == -1 ) {
	    ListOfNodes[count] = globalIndex+1;
	    ++count;
	  }
	}
      }
      ListOfNodes[count] = globalIndex;
      ++count;
    }
*/
    /*
    cout << "count = " << count << endl;
    for( int i=0 ; i<count ; i++ ) {
      cout << "ListOfNodes[" << i << "] = " << ListOfNodes[i] << endl;
    }
    */

	////int count = 0;

	////int Length = count;
    ////int* ListOfNodes = new int[Length];

	////cout << "\n   NumMyElements_  :: " << NumMyElements_;
	////for( int i=0 ; i<NumMyElements_ ; ++i ) {
	////	ListOfNodes[i] = MyGlobalElements[i];
	////}
  
    // create a Map defined using ListOfNodes

    ////ImportMap_ = new Epetra_Map(-1,count,ListOfNodes,0,Map_.Comm());

    ////Importer_ = new  Epetra_Import(*ImportMap_,Map_);

//#ifdef Debug_Level_1
	////cout << "\n      Comm.MyPID  count  " << count;
	////cout << "\n      ImportMap_         " << ImportMap_;
	////cout << "\n      Importer_          " << Importer_;
	////cout << "\n      MyGlobalElements          " << MyGlobalElements;
	////cout << "\n      ListOfNodes               " << ListOfNodes;
//#endif

	////delete[] MyGlobalElements;
    //// delete[] ListOfNodes;

    //// return;
    
	////}



  // application of the MyTestLinearOperator operator
  int Apply( const Epetra_MultiVector & X,
	         Epetra_MultiVector & Y ) const
  {

	  
#ifdef Debug_Level_1
	cout << "\nX :: \n" << X;
#endif
    
    // maybe some error checks on MultiVector Lenghts
    // for the future...
    
    //Epetra_MultiVector Xext((*ImportMap_),X.NumVectors());

    // this will contain local nodes and the required extenal nodes
    //Xext.Import(X,*Importer_,Insert);

#ifdef Debug_Level_1
    cout << "X.MyLength()   :: " << X.MyLength()   << "\n\n";
	cout << "globalRow :: \n";
#endif
    

	for( int i=0 ; i<X.MyLength() ; ++i ) {
      
      int globalRow = Map_.GID(i);
      
#ifdef Debug_Level_1
      cout << globalRow << "\n";
#endif
	  //cout << "X.NumVectors() :: " << X.NumVectors() << "\n";

      for( int vec=0 ; vec<X.NumVectors() ; ++vec ) {      		  
		  //Y[vec][i] = Linear_Coef * X[vec][i];
		  Y[vec][i] = X[vec][i];
		  //cout << "X[vec][i] :: " << X[vec][i] << "     Y[vec][i] :: " << Y[vec][i] << "\n";
      }
	}
        
#ifdef Debug_Level_1
	cout << "\nY :: \n" << Y;
#endif

	return(0);
  }



  // other function
  int SetUseTranspose( bool UseTranspose) 
  {
    return(0);
  }



  int ApplyInverse( const Epetra_MultiVector & X,
		            Epetra_MultiVector & Y ) const
  {
    return 0;
  }



  double NormInf() const
  {
    return( abs(MyMainDiag_) );
  }



  const char * Label () const
  {
    return "MyTestLinearOperator";
  }



  bool UseTranspose() const
  {
    return false;
  }



  bool HasNormInf () const
  {
    return true;
  }
  


  const Epetra_Comm & Comm() const
  {
    return( Map_.Comm() );
  }



  const Epetra_Map & OperatorDomainMap() const
  {
    return( Map_ );
  }
  


  const Epetra_Map & OperatorRangeMap() const
  {
    return( Map_ );
  }

  
private:

  Epetra_Map Map_;
  int NumMyElements_;
  int NumGlobalElements_;
  double MyMainDiag_;             // value in the MyMainDiag
  Epetra_Import *Importer_;
  Epetra_Map *ImportMap_;

};

  /******************************************************************
   ** E N D    OF
   ** MyTestLinear Operator  ( Epetra_Operator )
   ** 
   ******************************************************************/










void Trilinos_Interface(
				int           *FromFortran__var1,
//				int           *FromFortran__var2,      //[]
//				double        *FromFortran__var3,      //[]
//				int           *FromFortran__var4,
//				double        *FromFortran__var5,
				int           *FromFortran__var6)

{

// int main(int argc, char *argv[])
// {



#ifdef HAVE_MPI
  //MPI_Init(&argc, &argv);
  Epetra_MpiComm Comm(MPI_COMM_WORLD);
#else
  Epetra_SerialComm Comm;
#endif








  /******************************************************************
  ** A s s i g n i n g     G l o b a l     V a r i a b l e s 
  ******************************************************************/
 
  var1                =  *FromFortran__var1;
//  var4                =  *FromFortran__var4;
//  var5                =  *FromFortran__var5;
  var6                =  *FromFortran__var6;
 


  /******************************************************************
  ** A s s i g n i n g     G l o b a l     A r r a y s 
  ******************************************************************/

//  var2                =  *FromFortran__var2;
//  var3                =  *FromFortran__var3;



  cout << " \n\n var1  : " << var1 ;
  cout << " \n\n var6  : " << var6 ;





  // global dimension of the problem, could be any positive number
  int NumGlobalElements( 17 );


  // create a linear map
  // linear decomposition (for simplicity, could be general)
  Epetra_Map Map(NumGlobalElements,0,Comm );


  // local number of rows
  int NumMyElements = Map.NumMyElements();

  
  // get update list
  int * MyGlobalElements = new int [NumMyElements];
  Map.MyGlobalElements( MyGlobalElements );
  //Epetra_IntSerialDenseVector MyGlobalElements(NumMyElements);
  //Map.MyGlobalElements( MyGlobalElements.Values() );


//#ifdef Debug_Level_1
  cout << "\n Map  :: \n" << Map;
//#endif



  // Define a linear operator, as previously defined in class   MyTestLinearOperator
  MyTestLinearOperator Lu(1.0,Map);






#ifdef Debug_Level_1
  // T E S T     Lu  and  Lu.Apply 
  // define two vectors based on Map
  Epetra_Vector Lu_In(Map);
  Epetra_Vector Lu_Out(Map);

  // x is a linear function, Laplace applied to it
  for( int i=0 ; i<NumMyElements ; ++i ) 
    Lu_In[i] = 1.0*MyGlobalElements[i];

  Lu.Apply(Lu_In,Lu_Out);

  cout << "\n Lu_In  :: \n" << Lu_In;
  cout << "\n Lu_Out :: \n" << Lu_Out;
#endif
 






  // create u and v vectors
  Epetra_Vector u(Map);
  Epetra_Vector v(Map);

  v.PutScalar(1.054);  // RHS
  for( int i=0 ; i<NumMyElements ; ++i ) 
    v[i] *= MyGlobalElements[i];
  u.Random();          // Initial Guess   u0
  u[NumMyElements-1] = -1000;

//#ifdef Debug_Level_1
  cout << "\n u  :: \n" << u;
  cout << "\n v  :: \n" << v;
//#endif






  /******************************************************************
   ** AZTECOO INTERFACE
   ** 
   ******************************************************************/


  // ==================== AZTECOO INTERFACE ======================
  
  // create(Define)  Epetra_LinearProblem  Object
  // [ § 4.4 of  Trilinos10.6Tutorial.pdf ]
  Epetra_LinearProblem Problem(&Lu,&u,&v);
  cout << "\n After     Epetra_LinearProblem Problem(&Lu,&u,&v); \n";


  // create AztecOO instance(object)
  AztecOO Solver(Problem);
  cout << "\n After     AztecOO Solver(Problem); \n";


  // To choose among the different AztecOO parameters, the user can create two vectors,
  // usually called options and params, set them to the default values, and then override with
  // the desired parameters. Here’s how to set default values:
  // int options[AZ_OPTIONS_SIZE];
  // double params[AZ_PARAMS_SIZE];
  // AZ_defaults(options, params);
  // Solver.SetAllAztecOptions( options );
  // Solver.SetAllAztecParams( params );
  // The latter two functions copy the values of options and params to variables internal to the AztecOO object.
  //
  // OR 
  // Alternatively, it is possible to set specific parameters without creating options and params, 
  //                using the AztecOO methods SetAztecOption() and SetAztecParams()
  //
  //
  // P r e c o n d i t i o n e r s
  //   Preconditioners fall into two categories. 
  //   In the FIRST category are preconditioners that are a function of the entires of the coefficient matrix. 
  //   Examples include Jacobi, Gauss-Seidel, incomplete factorizations, and domain decomposition preconditioners. Jacobi,ILU,...
  //   The SECOND category contains preconditioners such as polynomial preconditioners 
  //               that are defined by the action of the matrix on some set of vectors. 
  //   Note that only category two preconditioners apply in ""matrix free mode"".
  // Solver.SetAztecOption( AZ_precond, AZ_Jacobi );  As explained above, this is NOT working for Matrix-Free   
  Solver.SetAztecOption( AZ_precond, AZ_none ); 
  cout << "\n After     Solver.SetAztecOption( AZ_precond, AZ_none ); \n";

  
  // Finally solve the linear system, with a maximum of 1000 iterations and the residual error norm threshold 10^?9:
  Solver.Iterate(1000,1E-9);
  cout << "\n After     Solver.Iterate(1000,1E-9); \n";

  // ==================== END OF AZTECOO INTERFACE ================







  if( Comm.MyPID() == 0 ) {
    cout << "Solver performed " << Solver.NumIters() 
     << " iterations.\n";
    cout << "Norm of the true residual = " << Solver.TrueResidual() << endl;
  }








//#ifdef Debug_Level_1
  cout << "\n u  :: \n" << u;
  cout << "\n v  :: \n" << v;
//#endif





#ifdef HAVE_MPI
  //MPI_Finalize();
#endif

  //return(EXIT_SUCCESS);

}
