!==============================================================================
! Sensitivity to the Radial Location of Asymmetric Momentum Forcing
! in Idealized Tropical Cyclones Using the UASE Framework
!
! Authors: Ruicong Qin and Zhanhong Ma
!
! Description:
!   This program investigates the sensitivity of tropical cyclone secondary
!   circulation and associated tangential wind tendencies to the radial
!   location of prescribed asymmetric momentum forcing.
!
!   The asymmetric momentum forcing is prescribed as an azimuthal
!   wavenumber-1 perturbation with a fixed amplitude and spatial scale.
!   A series of 22 sensitivity experiments is conducted by varying the
!   radial location of the forcing center from 10 to 150 km.
!
!   The induced secondary circulation is diagnosed by numerically solving
!   the streamfunction equation within the UASE framework.
!
! Input files:
!   avephys.dat   : Background axisymmetric atmospheric fields.
!   balancedSE.dat: Balanced secondary circulation.
!
! Output files:
!   onlymmts_loc_rXXX.dat
!   XXX denotes the radial location of the forcing center in kilometers.
!   Each file contains the following diagnostic fields:
!
!     Record 1 - Induced radial velocity (m/s)
!     Record 2 - Induced vertical velocity (m/s)
!     Record 3 - Induced tangential wind tendency (m/s^2)
!     Record 4 - Prescribed asymmetric momentum forcing (m/s^2)
!
! Notes:
!   Users may modify the array 'mmt_loc' in the main program to specify
!   different radial locations of the momentum forcing center.
!
!   The amplitude and spatial scales of the momentum forcing can be
!   customized in the function 'asy_mmts'.
!
!   The current configuration evaluates the response at an azimuthal
!   angle of 0 degrees, corresponding to the maximum negative
!   momentum forcing.
!==============================================================================
module forces_module
implicit none
integer,parameter,public::mix=301,mkx=41,ang=360,nfile=5
integer,parameter,public::recl_size=mix*mkx*4
real,parameter,public::dr=1000.0,dz=500.0,top=20000.0,Rd=287.0,cp=1004.5,g=9.8062,fcori=0.0000498815,p0=100000.0
real,dimension(1:mix,1:mkx)::bu,bw,bv,bth,bprs,pu,pv,pw,pth,pprs,selected_var  &
,rho
real,dimension(1:mix,1:mkx)::bxi,beta,bzeta,bomega,pxi,peta,pzeta,pomega  ! beta is not β, is b-eta(η)
real,dimension(1:mix,1:mkx)::pdr_bv,pdr_pv,pdr_pth,pdr_bth,  &
pdz_bv,pdz_pv,pdz_pth,pdz_bth,  & ! pd means partial differential  
pdl_pprs,pdl_pth,pdl_pv
real,dimension(1:mix,1:mkx)::inverse_r, grid_r  ! bxi_r=bxi/r
! terms of forces are additive (plus/minus sign is inside of the term )
real, dimension(1:mix,1:mkx)::bunblc1,bunblc2,asy1,asy2,punblc1,punblc2  ! unblc means unbalanced, asy means asymmetric
real, parameter :: pi_value =  3.141592654   ! π value
contains


subroutine read_file
    implicit none
    integer i,k,irec,file_size_bytes
    real r,z,x
    real,dimension(1:mix,1:mkx)::none

    close(16)
    irec=0
    open(16,file='avephys.dat',  &
    form='unformatted',access='direct',recl=mix*4)
        do k=1,mkx
        irec=irec+1
        read(16,rec=irec)(bv(i,k),i=1,mix)
        enddo
        do k=1,mkx
        irec=irec+1
        read(16,rec=irec)(bth(i,k),i=1,mix)
        enddo
        do k=1,mkx
        irec=irec+1
        read(16,rec=irec)(rho(i,k),i=1,mix)
        enddo
        do k=1,mkx
        irec=irec+1
        read(16,rec=irec)(bprs(i,k),i=1,mix)
        enddo

    open(15, file='balancedSE.dat', form='unformatted', access='direct', recl=recl_size)
        read(15, rec=1) bu      
        read(15, rec=2) bw      
    close(15)  

end subroutine read_file



subroutine save_single_var(filenum, var, name)
implicit none
integer filenum
real,dimension(1:mix,1:mkx)::var
CHARACTER(len=*)::name
open(filenum, file=trim(name), form='unformatted', access='direct', recl=recl_size)
write(filenum, rec=1) var
close(filenum)
end subroutine save_single_var


function central_pdr(va)
    implicit none
    integer i,k
    real,dimension(1:mix,1:mkx),INTENT(IN)::va
    real,dimension(1:mix,1:mkx)::central_pdr,pdr_va
    ! calculation of pdr
    do k=1,mkx
        do i=2,mix-1
        pdr_va(i,k)= (va(i+1,k)-va(i-1,k))/(2.0*dr)
        enddo
    i=1
    pdr_va(i,k)=(va(i+1,k)-va(i,k))/dr
    i=mix
    pdr_va(i,k)=(va(i,k)-va(i-1,k))/dr
    enddo
    central_pdr=pdr_va
end function central_pdr


function central_pdz(va)
    implicit none
    real,dimension(1:mix,1:mkx)::central_pdz,pdz_va 
    real,dimension(1:mix,1:mkx),INTENT(IN)::va
    integer i,k
    ! calculation of pdr
    do i=1,mix
        do k=2,mkx-1
        pdz_va(i,k)= (va(i,k+1)-va(i,k-1))/(2.0*dz)
        enddo
    k=1
    pdz_va(i,k)=(va(i,k+1)-va(i,k))/dz
    k=mkx
    pdz_va(i,k)=(va(i,k)-va(i,k-1))/dz
    enddo
    central_pdz=pdz_va
end function central_pdz


function central_pdl(va)

implicit none
real, dimension(1:360,1:mix,1:mkx)::central_pdl, pdl_va
real, dimension(1:360,1:mix,1:mkx),INTENT(IN)::va
integer i

do i = 3, 360 - 2
    pdl_va(i, :, :) = (-va(i+2,:,:)+8*va(i+1,:,:)-8*va(i-1,:,:)+va(i-2,:,:)) / (12 * pi_value / 180)
enddo
do i = 1,2
    pdl_va(i, :, :) = (va(i + 1, :, :) - va(i, :, :)) / (pi_value / 180)
enddo
do i = 359, 360
    pdl_va(i, :, :) = (va(i, :, :) - va(i - 1, :, :)) / (pi_value / 180)
enddo

central_pdl = pdl_va
end function central_pdl


function bhs()  
    implicit none
    real::z, r
    real,dimension(1:mix,1:mkx)::bhs
    ! local variables declaration
    ! core loc: (rb, zb)
    ! radius: (sigma_r, sigma_z)
    real, parameter :: rb=35e3,zb=6.5e3
    real, parameter :: sigma_r=12e3,sigma_z=5.5e3
    real, parameter :: theta_dot0 = 30.0/3600 
    integer :: i, k
    do k = 1, mkx
        z = (k-1)*dz
        do i = 1, mix
        r = (i-1)*dr
        bhs(i,k) = theta_dot0 * exp(-((r - rb) / sigma_r) ** 2 - ((z - zb) / sigma_z) ** 4)
        end do
    end do
end function bhs


function bmmts2(v)
    implicit none
    integer::i,k
    real::z,r
    real,dimension(1:mix,1:mkx),INTENT(IN)::v
    real,dimension(1:mix,1:mkx)::bmmts2
    real, parameter::k0=-1e-4,bl=800,gamma=1
    ! Main computation loop
    bmmts2=0.0
    do i = 1, mix
        do k = 1, mkx
        z=(k-1)*dz
            bmmts2(i,k) = k0*exp(-(z/bl)**gamma)*v(i,k)
        end do
    end do
end function bmmts2


end module forces_module

module calc
use forces_module  
implicit none
contains
function phi (A,B,C,M,N,F0)
    implicit none
    integer,parameter::Num=200000
    real z,r
    real,dimension(1:mix,1:mkx)::A,B,C,M,N,F0
    integer i,k
    real,dimension(1:mix,1:mkx)::RR,phi,phi_new,dif
    real epison
    integer cont

    phi(:,:)=0.0
    epison=0.000001
    do cont=1,Num
        phi(1,:)=0.0
        phi(mix,:)=phi(mix-1,:)
        phi(:,1)=0.0
        phi(:,mkx)=0.0
        do k=2,mkx-1
            do i=2,mix-1
                !partial differential eq: AΨrr+BΨrz+CΨzz+DΨr+EΨz=Forces
                !RR = (AΨrr+BΨrz+CΨzz+DΨr+EΨz-Forces)*dr**2*dz**2
                !Ψk+1 = Ψk + ωR/2 * (A/dr**2 + C/dz**2)**(-1)
                RR(i,k)=A(i,k)*dz*dz*(phi(i+1,k)+phi(i-1,k)-2.0*phi(i,k))  &
                        +C(i,k)*dr*dr*(phi(i,k+1)+phi(i,k-1)-2.0*phi(i,k))  &
                      
                        +0.25*B(i,k)*dr*dz*(phi(i+1,k+1)+phi(i-1,k-1)-phi(i+1,k-1)-phi(i-1,k+1))  &
                        +0.5*M(i,k)*dr*dz*dz*(phi(i+1,k)-phi(i-1,k))  &
                        +0.5*N(i,k)*dz*dr*dr*(phi(i,k+1)-phi(i,k-1))  &
                        -dr*dr*dz*dz*F0(i,k)

                phi_new(i,k)=phi(i,k)+RR(i,k)/(2.0*A(i,k)*dz*dz+2.0*C(i,k)*dr*dr)
                dif(i,k)=abs(phi_new(i,k)-phi(i,k))
                phi(i,k)=phi_new(i,k)
        enddo
       enddo
       if(maxVal(dif(2:mix-1,1:mkx-1))<epison)goto 333

       enddo
!       print*,RR(2:mix-1,2:mkx-1)
333       print*,phi(2,20),cont,maxVal(dif(2:mix-1,1:mkx-1))!, dif(2:mix-1,1:mkx-1)
end function phi


end module calc




module agpert
    use forces_module  
    implicit none
    real, dimension(mix, mkx):: pos_uw, neg_uw, ag_v
    real, dimension(mix, mkx) :: ag_pt, ag_prs

contains


function pos_agradient_wind() result(u_w)
    real :: u_w(mix, mkx)
    real :: uw_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    uw_max = 4.0      ! m/s
    rb = 35.0e3      ! m
    zb = 1.5e3       ! m
    sigma_r = 8.0e3  ! m
    sigma_z = 1.5e3  ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            u_w(i,j) = uw_max * exp(-((r-rb)/sigma_r)**2 - ((z-zb)/sigma_z)**4)
        end do
    end do
end function pos_agradient_wind


function neg_agradient_wind() result(v)
    real :: v(mix, mkx)
    real :: shift_distance, shifted_r, term1, term2, vertical_decay
    integer :: i, j, r, z
    
    shift_distance = 35.0e3  ! m
    v = 0.0 
    
    do i = 1, mix
        r = (i - 1) * dr
        shifted_r = r - shift_distance
        if (shifted_r >= 0.0) then
            do j = 1, 5  !
                z = (j - 1) * dz
                term1 = exp(-0.01 * shifted_r / 1000.0)
                term2 = exp(-0.1 * shifted_r / 1000.0)
                vertical_decay = exp(-z/1000.0)**2
                v(i,j) = -5.0 * (term1 - term2) * vertical_decay
            end do
        end if
    end do
end function neg_agradient_wind



function agradient_pt() result(pt)
    real :: pt(mix, mkx)
    real :: pt_min, rb, zb1, sigma_r1, sigma_z1
    real :: pt_max, zb2, sigma_r2, sigma_z2
    integer :: i, j, r, z
    
    pt_min = -2.0    ! K
    rb = 0.0         ! m
    zb1 = 3.0e3      ! m
    sigma_r1 = 35.0e3! m
    sigma_z1 = 3.0e3 ! m
    
    pt_max = 2.0     ! K
    zb2 = 16.0e3     ! m
    sigma_r2 = 10.0e3! m
    sigma_z2 = 1.0e3 ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            pt(i,j) = pt_min * exp(-((r-rb)/sigma_r1)**2 - ((z-zb1)/sigma_z1)**4) &
                    + pt_max * exp(-((r-rb)/sigma_r2)**2 - ((z-zb2)/sigma_z2)**4)
        end do
    end do
end function agradient_pt


end module agpert



module asypert
!asy_heat_source,asy_p,asy_pt,asyv_func
    use forces_module  
    implicit none
    real, dimension(mix, mkx) :: asyth, asyv, asymmts, asyhs, asyprs
    

    
contains

function asy_heat_source() result(heat_source)
    real :: heat_source(mix, mkx)
    real :: heat_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    heat_max = 9.0e-4  ! K/s
    rb = 35.0e3    ! m
    zb = 6.5e3     ! m
    sigma_r = 12.0e3 ! m
    sigma_z = 5.5e3 ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            heat_source(i,j) = heat_max * exp(-((r-rb)/sigma_r)**2 - ((z-zb)/sigma_z)**4)
        end do
    end do
end function asy_heat_source


function asy_mmts(rb) result(mmt_s)
    real :: mmt_s(mix, mkx)
    real :: mmts_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    mmts_max = - 6.0 / 3600.0  
    ! rb = 120.0e3    ! m
    zb = 0    ! m
    sigma_r = 13.0e3 ! m
    sigma_z = 0.5e3 ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            mmt_s(i,j) = mmts_max * exp(-((r-rb)/sigma_r)**2 - (z/sigma_z)**4)
        end do
    end do
end function asy_mmts


function asy_p() result(pert_prs)
    real :: pert_prs(mix, mkx)
    real :: pert_prs_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    pert_prs_max = -100  ! Pa
    rb = 35e3    ! m
    zb = 0.0       ! m
    sigma_r = 15.0e3 ! m
    sigma_z = 6e3 ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            pert_prs(i,j) = pert_prs_max * exp(-((r-rb)/sigma_r)**2 - (z/sigma_z)**1.5)
            ! pert_prs(i,j)=pert_prs_max*(exp(-0.01*r/1000)-exp(-0.1*r/1000))*exp(-(z/8e3)**1.5)
        end do
    end do
end function asy_p

function asy_pt() result(pt)
    real :: pt(mix, mkx)
    real :: heat_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    heat_max = 1.0    ! K
    rb = 35.0e3        ! m
    zb = 9e3        ! m
    sigma_r = 13.0e3  ! m
    sigma_z = 5.0e3   ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            pt(i,j) = heat_max * exp(-((r-rb)/sigma_r)**2 - ((z-zb)/sigma_z)**4)
        end do
    end do
end function asy_pt


end module asypert


program main    
    use forces_module
    use calc
    use ieee_arithmetic
    use agpert
    use asypert
    
    implicit none
    integer i,j,k,orec,sigh,lam,l,nn
    real r,z
    real,dimension(1:mix,1:mkx)::pphi,pphi_u,pphi_w,bphi,bphi_u,bphi_w
    real,dimension(1:mix,1:mkx)::bA,bB1,bB2,bB,bC,bM,bN,  &
pA,pB1,pB2,pB,pC,pM,pN
    real,dimension(1:mix,1:mkx)::delta,minus_plus, bexner, pexner, &
    pdz_bexner, pdr_bexner, pdz_pexner, pdr_pexner
    real,dimension(1:mix,1:mkx)::u,w,hs,mmts,phs,pmmts,F2
    real,dimension(1:mix,1:mkx)::GG,A,B,C,M,N,F1,sephi,pi,  &
    F11, F12, F13,  &
    term1, term2, term3, &
    v_tendency, th_tendency
    real,dimension(1:360, 1:mix, 1:mkx)::j_pdl_pprs,j_pdl_pth,j_pdl_pv
    real,dimension(360, mix, mkx) :: jth, jv, jmmts, jhs, jprs
    character*3  :: c3
    character*2  :: c2
    character*1  :: c1
    real, dimension(360) :: degs, rads
    real, dimension(22) :: mmt_loc = [10,15,20,25,30,35,40,45,50,55,60,65,70,75,80,90,100,110,120,130,140,150]
    real rad
    ! integer,parameter:: adjust=1.35e2

do sigh = 1, 22
    !!!!!!!!!!!!!!!!!!!!!!! n=0: symmetric agradient perturbation!!!!!!!!!!!!
    pos_uw = pos_agradient_wind()
    neg_uw = neg_agradient_wind()
    ag_v = pos_uw + neg_uw

    ag_pt = agradient_pt()


    !!!!!!!!!!!!!!!!!!!!! n>0: asymmetric (agradient) perturbation!!!!!!!!!!!
    
    degs = [(i-1, i=1, 360)]
    rads = degs * (3.141592653589793/180.0)
    
    ! Amplitude of each asymmetric perturbation
    asyth = asy_pt()
    asymmts = asy_mmts(1e3*mmt_loc(sigh))
    asyhs = asy_heat_source()
    asyprs = asy_p()


    do k = 1, 360
        do j = 1, mkx
            do i = 1, mix
                jth(k,i,j) = asyth(i,j) * cos(rads(k))
                jmmts(k,i,j) = asymmts(i,j) * cos(rads(k))
                jhs(k,i,j) = asyhs(i,j) * cos(rads(k))
                jprs(k,i,j) = asyprs(i,j) * cos(rads(k))
            
            end do
        end do
    end do

    j_pdl_pprs =central_pdl(jprs)
    j_pdl_pth = central_pdl(jth)


    do k=1,mkx
        do i=1,mix
            r=i*dr
            grid_r(i,k)=r
            inverse_r(i,k)=1/r
        enddo
    enddo

    call read_file
    
    GG = bv**2*inverse_r + fcori * bv
    hs=bhs()
    mmts=bmmts2(bv)
    
    pdz_bv = central_pdz(bv)
    pdz_bth = central_pdz(bth)
    pdr_bv = central_pdr(bv)
    pdr_bth = central_pdr(bth)

    bomega=bv*inverse_r
    bxi=2*bomega+fcori
    bzeta=bomega+pdr_bv
    beta=bzeta+fcori


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  PartII：unbalanced SE calculation  !!!!!!!!!!!!!!!!!!!!!!!!!!!!

    ! !=====================================
    do lam=1, 1
    print *, "lambda =", degs(lam)
    ! !=====================================

    pth= ag_pt + jth(lam,:,:)   

    pv  = ag_v 
    phs = jhs(lam,:,:) 
    pmmts=jmmts(lam,:,:)
    pdl_pth=j_pdl_pth(lam,:,:)
    pdl_pprs=j_pdl_pprs(lam,:,:)

    
    pdr_pv = central_pdr(pv)

    pomega=pv*inverse_r
    pzeta=pomega+pdr_pv
    pxi=2*pomega+fcori
    peta=pzeta+fcori

    pdr_pth=central_pdr(pth)
    pdz_pv=central_pdz(pv)
    pdz_pth=central_pdz(pth)
    
    pA=g*inverse_r/(rho*bth)*pdz_bth
    pB1=-g*inverse_r/(rho*bth)*pdr_bth
    pB2=-bxi*inverse_r/rho*pdz_bv
    pC=bxi*beta*inverse_r/rho
    pM=central_pdr(pA)+central_pdz(pB2)
    pN=central_pdz(pC)+central_pdr(pB1)
    pB=pB1+pB2
    

    !!!!!!!!!!!!!!!!!! 
    ! F11=central_pdz(bxi*(bu*pzeta+bw*pdz_pv))-central_pdr(g/bth*(bu*pdr_pth+bw*pdz_pth))
    ! F12=central_pdz(bxi*inverse_r*pdl_pprs/rho)-central_pdr(g*bomega/bth*pdl_pth)
    ! F13=-central_pdz(bxi*pmmts)+central_pdr(g/bth*phs)
 
    F11=-central_pdz(bxi*pmmts)

    pphi=phi(pA,pB,pC,pM,pN,F11)
    pphi_u = - central_pdz(pphi)*inverse_r/rho
    pphi_w = central_pdr(pphi)*inverse_r/rho

    v_tendency = -pphi_u*beta-pphi_w*pdz_bv
    
    nn=mmt_loc(sigh)
    if(nn<10)then
    write(c1,'(I1.1)') nn
    c3(1:2)='00'        
    c3(3:3)=c1        
    endif
    if((nn.ge.10).and.(nn<100))then
    write(c2,'(I2.2)') nn
    c3(1:1)='0'        
    c3(2:3)=c2        
    endif
    if(nn.ge.100)then
    write(c3,'(I3.3)') nn       
    endif

    open(114, file='onlymmts_loc_r'//c3//'.dat', form='unformatted', access='direct', recl=recl_size)
    write(114, rec=1) pphi_u
    write(114, rec=2) pphi_w
    write(114, rec=3) v_tendency
    write(114, rec=4) pmmts
    close(114)

    end do
end do
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


end program main
