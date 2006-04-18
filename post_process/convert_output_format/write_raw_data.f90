!
! write raw data into a file to be read 
! data is written as vectors
!
MODULE write_field_mod
  USE precision
  USE share_consts
  USE pde
  USE sizes
!  USE wlt_trns_util_mod

CONTAINS 
 


! 
!     ------------ 
!
!     write  data field
! 
!     ------------ 
! 
      subroutine write_field(u, n1, n2, n3,filename) 

        implicit none 

       
        integer n1, n2, n3 
        real (pr) u(1:3,n1,n2,n3) 


        character (*) filename
        real (pr) the_viscosity

        
        integer i, j, k
        integer IUNIT  

	    IUNIT = 200


        !write u
        !!write(*,*) 'write_field(): File opened to write output field:',filename
        !!write(*,*)  TRIM(filename)//'_raw_u'
        !!open(unit=IUNIT, FILE=TRIM(filename)//'_raw_u', FORM='unformatted')
        !!WRITE(IUNIT) (((real(u(i,j,k),4),i=1,n1),j=1,n2),k=1,n3)
        !!close(IUNIT)
	    !!write(*,*) 'End  writing output field:', TRIM(filename)//'_raw_u'

        !write v
        !!write(*,*) 'write_field(): File opened to write output field:',filename
        !!write(*,*)  TRIM(filename)//'_raw_v'
        !!open(unit=IUNIT, FILE=TRIM(filename)//'_raw_v', FORM='unformatted')
        !!WRITE(IUNIT) (((real(v(i,j,k),4),i=1,n1),j=1,n2),k=1,n3)
        !!close(IUNIT)
	    !!write(*,*) 'End  writing output field:', TRIM(filename)//'_raw_v'

        !write w
        !!write(*,*) 'write_field(): File opened to write output field:',filename
        !!write(*,*)  TRIM(filename)//'_raw_w'
        !!open(unit=IUNIT, FILE=TRIM(filename)//'_raw_w', FORM='unformatted')
        !!WRITE(IUNIT) (((real(w(i,j,k),4),i=1,n1),j=1,n2),k=1,n3)
        !!close(IUNIT)
	    !!write(*,*) 'End  writing output field:', TRIM(filename)//'_raw_w'

        !write field
        write(*,*) 'write_field(): File opened to write output field:',filename
        write(*,*)  TRIM(filename)//'.raw'
		!u(1,1,1,1) = 1001
		!u(2,1,1,1) = 1002
		!u(3,1,1,1) = 1003
		!u(1,n1,n2,n3) = 2001
		!u(2,n1,n2,n3) = 2002
		!u(3,n1,n2,n3) = 2003

        open(unit=IUNIT, FILE=TRIM(filename)//'.raw', FORM='unformatted',ACCESS='direct', RECL=8*3*n1*n2*n3)
        !WRITE(IUNIT, REC=1) u
			WRITE(IUNIT, REC=1) ((( real(u(1:3,i,j,k),4)  ,i=1,n1),j=1,n2),k=1,n3)
        close(IUNIT)
	    write(*,*) 'End  writing output field:', TRIM(filename)//'.raw'

        !write magnitude
        !!write(*,*) 'write_field(): File opened to write output field:',filename
        !!write(*,*)  TRIM(filename)//'_raw_mag'
        !!open(unit=IUNIT, FILE=TRIM(filename)//'_raw_mag', FORM='unformatted')
        !!WRITE(IUNIT) (((real( sqrt(u(i,j,k)**2 + v(i,j,k)**2 + w(i,j,k)**2),4),i=1,n1),j=1,n2),k=1,n3)
        !!close(IUNIT)
	    !!write(*,*) 'End  writing output field:', TRIM(filename)//'_raw_mag'


        
      end subroutine write_field

END MODULE write_field_mod

