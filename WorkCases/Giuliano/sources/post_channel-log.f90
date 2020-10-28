program postlog

real :: j1, j1tot
real :: j2, j2tot
real :: j3, j3tot
real :: j4, j4tot
real :: j5, j5tot
real :: j6, j6tot
real :: j7, j7tot
real :: j8, j8tot

Re=3000.

OPEN (UNIT=11, FILE='results/channel_AMD50NC_R3000_M1p5_OSN.p0_log', FORM='formatted', STATUS='UNKNOWN')
ni = 93540   !eps=0.015

!OPEN (UNIT=11, FILE='results/channel_AMD47NC_R3000_M1p5_OSN.p0_log', FORM='formatted', STATUS='UNKNOWN')
!ni = 131314  !eps=0.025

!OPEN (UNIT=11, FILE='results/channel_AMD48NC_R3000_M1p5_OSN.p0_log', FORM='formatted', STATUS='UNKNOWN')
!ni = 142000  !eps=0.050

!OPEN (UNIT=11, FILE='results/channel_AMD49NC_R3000_M1p5_OSN.p0_log', FORM='formatted', STATUS='UNKNOWN')
!ni = 210000  !eps=0.075



!Re=4880.

!OPEN (UNIT=11, FILE='results/channel_AMD55NC_R4880_M3p0_OSN.p0_log', FORM='formatted', STATUS='UNKNOWN')
!ni = 48213   

!OPEN (UNIT=11, FILE='results/channel_AMD53NC_R4880_M3p0_OSN.p0_log', FORM='formatted', STATUS='UNKNOWN')
!ni = 75833  

!OPEN (UNIT=11, FILE='results/channel_AMD70NC_R4880_M3p0_OSN.p0_log', FORM='formatted', STATUS='UNKNOWN')
!ni = 54308 

j1tot=0
j2tot=0
j3tot=0
j4tot=0
j5tot=0
j6tot=0
j7tot=0
j8tot=0
wltm = 0

DO i=1, ni
 IF (Re.eq.3000.) READ(11,*)  t,dt,jlev,nwlt,nx,ny,nz,eps,j1,j2,j3,j4,j5,j6,j7,j8
 IF (Re.eq.4880.) READ(11,*)  t,dt,jlev,nwlt,nx,ny,nz,eps,j1,j2,j3,j4,j5,j6,j7,j8,j9
 j1tot = j1tot + j1
 j2tot = j2tot + j2
 j3tot = j3tot + j3
 j4tot = j4tot + j4
 j5tot = j5tot + j5
 j6tot = j6tot + j6
 j7tot = j7tot + j7
 j8tot = j8tot + j8
 wltm = wltm + nwlt
ENDDO

CLOSE(11)


PRINT*, '------------------------------------'
PRINT*, '------------------------------------'

PRINT*, j1tot/ni, j2tot/ni, j3tot/ni, j4tot/ni, j5tot/ni, j6tot/ni, j7tot/ni, j8tot/ni
PRINT*, 'wltm=', wltm/ni 

PRINT*, '------------------------------------'
PRINT*, '------------------------------------'

nz=32
PRINT*, 'comp lev 3:', (1.5*nz*(nz+1)*nz - j3tot/ni) / (1.5*(nz+1)*nz**2) * 100.
nz=64
PRINT*, 'comp lev 4:', (1.5*nz*(nz+1)*nz - j4tot/ni) / (1.5*(nz+1)*nz**2) * 100.
nz=128
PRINT*, 'comp lev 5:', (1.5*nz*(nz+1)*nz - j5tot/ni) / (1.5*(nz+1)*nz**2) * 100.
nz=256
PRINT*, 'comp lev 6:', (1.5*nz*(nz+1)*nz - j6tot/ni) / (1.5*(nz+1)*nz**2) * 100.
nz=512
PRINT*, 'comp lev 7:', (1.5*nz*(nz+1)*nz - j7tot/ni) / (1.5*(nz+1)*nz**2) * 100.
nz=1024
PRINT*, 'comp lev 8:', (1.5*nz*(nz+1)*nz - j8tot/ni) / (1.5*(nz+1)*nz**2) * 100.





stop

end

