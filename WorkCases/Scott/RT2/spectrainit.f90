  USE precision
  USE fft_module

  INTEGER :: i, j, k
  INTEGER, PARAMETER :: NX=2
  INTEGER, PARAMETER :: NY=2
  INTEGER, PARAMETER :: NZ=2
  REAL (pr), PARAMETER :: LX=2.0_pr
  REAL (pr), PARAMETER :: LY=2.0_pr
  REAL (pr), PARAMETER :: LZ=2.0_pr
  REAL (pr), PARAMETER :: k0=6.0_pr
  REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: uu

  ALLOCATE(uu(NX,NY,NZ))

  CALL RANDOM_NUMBER(uu)


  WRITE(*,*) ' random u = ', uu
end
