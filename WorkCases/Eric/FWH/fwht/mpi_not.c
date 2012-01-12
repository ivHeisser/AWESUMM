#include<stdio.h>
#include<stdlib.h>
#include<string.h>

#define CHARACTER 19
#define LOGICAL1  118
#define LOGICAL2  218
#define LOGICAL4  18
#define INTEGER1  20
#define INTEGER2  21
#define INTEGER4  22
#define INTEGER8  23
#define REAL4     24
#define REAL8     25
#define REAL16    26
#define COMPLEX8  16
#define COMPLEX16 17
#define COMPLEX32 117

void mpi_init_( int *ierr )
{
  *ierr = 0;
}

void mpi_comm_split_( int *comm, int *color, int *key, 
		     int *sub_comm, int *ierr )
{
  *sub_comm = 0;
  *ierr = 0;
}

void mpi_comm_rank_( int *comm, int *id, int *ierr )
{
  *id = 0;
  *ierr = 0;
}

void mpi_comm_size_( int *comm, int *tasks, int *ierr )
{
  *tasks = 1;
  *ierr = 0;
}

void mpi_barrier_( int *comm, int *ierr )
{
  *ierr = 0;
}

void mpi_abort_( int *comm, int *num, int *ierr )
{
  printf("Aborting with error code %d\n", *num);
  exit(*num);
  *ierr = 0;
}

void mpi_finalize_( int *ierr )
{
  *ierr = 0;
}

void mpi_sendrecv_(void *sendbuf, int *send_ct, int *data_type_send, 
		  int *task_send, int *msg_id_send, 
		  void *recvbuf, int *recv_ct, 
		  int *data_type_recv, int *task_recv, int *msg_id_recv, 
		  int *comm, int *status, int *ierr )
{

  switch( *data_type_send ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, *send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, *send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, *send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, *send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, *send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  }

  *ierr = 0;
}

void mpi_send_( void *data, int *count, int *data_type, 
	       int *task, int *msg_id, int *comm, int *ierr )
{

  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION send\n");
  exit(1);
  *ierr = 0;
}

void mpi_isend_( void *data, int *count, int *data_type, 
	       int *task, int *msg_id, int *comm, int *ierr )
{

  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION isend\n");
  exit(1);
  *ierr = 0;
}

void mpi_irecv_( void *data, int *count, int *data_type, 
	       int *task, int *msg_id, int *comm, int *status, int *ierr )
{
  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION irecv\n");
  exit(1);
  *ierr = 0;
}

void mpi_recv_( void *data, int *count, int *data_type, 
	       int *task, int *msg_id, int *comm, int *status, int *ierr )
{
  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION recv\n");
  exit(1);
  *ierr = 0;
}

void mpi_allreduce_( void *sendbuf, void *recvbuf, int *send_ct, 
		    int *data_type, int *operation, int *comm, int *ierr )
{

  switch( *data_type ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, *send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, *send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, *send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, *send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, *send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  }

  *ierr = 0;
}

void mpi_reduce_( void *sendbuf, void *recvbuf, int *send_ct, 
		  int *data_type, int *operation, int *id, 
		  int *comm, int *ierr )
{

  switch( *data_type ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, *send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, *send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, *send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, *send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, *send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  }

  *ierr = 0;
}


void mpi_gather_( void *sendbuf, int *send_ct, int *data_type_send, 
		 void *recvbuf,
		 int *recv_ct, int *data_type_recv, int *task, 
		 int *comm, int *ierr )
{

  switch( *data_type_send ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, *send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, *send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, *send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, *send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, *send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, *send_ct * 1);
    break;
  }

  *ierr = 0;
}

void mpi_bcast_( void *data, int *count, int *data_type, int *task, 
		int *comm, int *ierr )
{
  *ierr = 0;
}

void mpi_get_count_(int *status, int *data_type, int *count, int *ierr)
{
  *count  = 0;
  *ierr = 0;
}

int mpi_waitall_(int count, int *requests, int*statuses)
{
  return(0);
}



/* NOW FOR THE C VERSIONS  */


int MPI_Init( int *argc, char **argv )
{
  return(0);
}

int MPI_Comm_split( int comm, int color, int key, 
		     int *sub_comm )
{
  *sub_comm = 0;
  return(0);
}

int MPI_Comm_rank( int comm, int *id )
{
  *id = 0;
  return(0);
}

int MPI_Comm_size( int comm, int *tasks )
{
  *tasks = 1;
  return(0);
}

int MPI_Barrier( int comm )
{
  return(0);
}

int MPI_Abort( int comm, int num )
{
  printf("Aborting with error code %d\n", num);
  exit(num);
  return(0);
}

int MPI_Finalize( void )
{
  return(0);
}

int MPI_Sendrecv(void *sendbuf, int send_ct, int data_type_send, 
		  int task_send, int msg_id_send, 
		  void *recvbuf, int recv_ct, 
		  int data_type_recv, int task_recv, int msg_id_recv, 
		  int comm, int status )
{

  switch( data_type_send ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  }

  return(0);
}

int MPI_Send( void *data, int count, int data_type, 
	       int task, int msg_id, int comm )
{

  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION Send\n");
  exit(1);
  return(0);
}

int MPI_Isend( void *data, int count, int data_type, 
	       int task, int msg_id, int comm )
{

  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION Isend\n");
  exit(1);
  return(0);
}

int MPI_Irecv( void *data, int count, int data_type, 
	       int task, int msg_id, int comm, int *status )
{
  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION Irecv\n");
  exit(1);
  return(0);
}

int MPI_recv( void *data, int count, int data_type, 
	       int task, int msg_id, int comm, int *status )
{
  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION recv\n");
  exit(1);
  return(0);
}

int MPI_Recv( void *data, int count, int data_type, 
	       int task, int msg_id, int comm, int *status )
{
  printf("TRYING TO SEND A MESSAGE FOR A SERIAL COMPILATION Recv\n");
  exit(1);
  return(0);
}

int MPI_Allreduce( void *sendbuf, void *recvbuf, int send_ct, 
		    int data_type, int operation, int comm )
{

  switch( data_type ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  }

  return(0);
}


int MPI_Reduce( void *sendbuf, void *recvbuf, int send_ct, 
		   int data_type, int operation, int id, int comm )
{

  switch( data_type ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  }

  return(0);
}



int MPI_Gather( void *sendbuf, int send_ct, int data_type_send, 
		 void *recvbuf,
		 int recv_ct, int data_type_recv, int task, 
		 int comm )
{

  switch( data_type_send ) {
  case CHARACTER: case INTEGER1: case LOGICAL1:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  case INTEGER2: case LOGICAL2:
    memcpy(recvbuf, sendbuf, send_ct * 2);
    break;
  case INTEGER4: case LOGICAL4: case REAL4:
    memcpy(recvbuf, sendbuf, send_ct * 4);
    break;
  case REAL8: case COMPLEX8:
    memcpy(recvbuf, sendbuf, send_ct * 8);
    break;
  case REAL16: case COMPLEX16:
    memcpy(recvbuf, sendbuf, send_ct * 16);
    break;
  case COMPLEX32:
    memcpy(recvbuf, sendbuf, send_ct * 32);
    break;
  default:
    memcpy(recvbuf, sendbuf, send_ct * 1);
    break;
  }

  return(0);
}

int MPI_Bcast( void *data, int count, int data_type, int task, 
		int comm )
{
  return(0);
}


int MPI_Get_count(int status, int data_type, int *count)
{
  *count  = 0;
  return(0);
}

int MPI_Waitall(int count, int *requests, int *statuses)
{
  return(0);
}



int MPI_Get_processor_name( char *process_name, int *namelen )
{
  strcpy( process_name, "local" );
  *namelen = 5;
  return(0);
}
