!==============================================================================
! Idealized Tropical Cyclone Diagnosis Using the UASE Framework
!
! Authors: Ruicong Qin and Zhanhong Ma
!
! Description:
!   This program performs dynamical diagnosis of an idealized tropical
!   cyclone using the UASE framework in cylindrical coordinates.
!   It constructs an idealized balanced vortex and diagnoses the secondary
!   circulation and tangential wind tendencies associated with balanced
!   and axisymmetric unbalanced processes.
!
! Main procedures:
!   1. Construct an idealized vortex in hydrostatic and gradient wind balance.
!   2. Diagnose the balanced secondary circulation driven by prescribed
!      diabatic heating and frictional forcing, both jointly and separately.
!   3. Diagnose the unbalanced secondary circulation associated with
!      prescribed agradient wind and potential temperature perturbations.
!   4. Calculate the associated tangential wind tendencies and their
!      individual contributions.
!
! Input files:
!   theta.dat : Boundary profile of potential temperature.
!   prs.dat   : Boundary profile of pressure.
!
! Output files:
!   avephys.dat   : Basic vortex fields, including tangential wind,
!                   potential temperature, density, and pressure.
!   balancedSE.dat: Balanced secondary circulation and associated
!                   tangential wind tendencies.
!   sym.dat       : Diagnostic results for axisymmetric unbalanced
!                   processes (azimuthal wavenumber n = 0).
!
! Notes:
!   The computational domain extends 300 km radially and 20 km vertically,
!   with radial and vertical grid spacings of 1 km and 0.5 km, respectively.
!
!   Users may customize the basic vortex structure, diabatic heating,
!   frictional forcing, and prescribed unbalanced perturbations to
!   investigate different dynamical processes.
!
!   Existing output files are reused to avoid redundant computations.
!   When modifying the experimental configuration, delete the relevant
!   output files to ensure that the corresponding results are recalculated.
!
!   Sensitivity analyses are provided separately.
!==============================================================================

module forces_module
implicit none
integer,parameter,public::mix=301,mkx=41,nfile=5
integer,parameter,public::recl_size=mix*mkx*4
real,parameter,public::dr=1000.0,dz=500.0,top=20000.0,Rd=287.0,cp=1004.5,g=9.8062,fcori=0.0000498815,p0=100000.0
real,dimension(1:mix,1:mkx)::bu,bw,bv,bth,bprs,pu,pv,pw,pth,pprs,selected_var  &
,rho
real,dimension(1:mix,1:mkx)::bxi,beta,bzeta,bomega,pxi,peta,pzeta,pomega  ! beta is not β, is b-eta(η)
real,dimension(1:mix,1:mkx)::pdr_bv,pdr_pv,pdr_pth,pdr_bth,  &
pdz_bv,pdz_pv,pdz_pth,pdz_bth,  & ! pd: partial differentiation  
pdl_pprs,pdl_pth,pdl_pv
real,dimension(1:mix,1:mkx)::inverse_r, grid_r  ! bxi_r=bxi/r
! terms of forces are additive (plus/minus sign is inside of the term )
real, dimension(1:mix,1:mkx)::bunblc1,bunblc2,punblc1,punblc2  ! unblc means unbalanced
real, parameter :: pi_value =  3.141592654   ! π value
integer :: io_status
logical :: file_exists

contains


subroutine read_file
    implicit none
    integer i,k,irec,file_size_bytes
    real r,z
    real,dimension(1:mix,1:mkx)::none

    inquire(file='avephys.dat', exist=file_exists, iostat=io_status)
    if (io_status /= 0) then
        print *, 'Error while inquiring about the file avephys.dat'
        stop
    end if
    
    if (.not. file_exists) then
        print *, 'Note: avephys.dat does not exist. Creating the file...'
        call vortex
    end if
    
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

    contains
    subroutine vortexwind (snx, snz, sdx_in, sdz_in, sttop_in, sv)
        implicit none
        integer, intent(in) :: snx, snz
        real, intent(in) :: sdx_in, sdz_in, sttop_in
        real, intent(out), dimension(snx, snz) :: sv
        real :: sdx, sdz, sttop

        sdx = sdx_in
        sdz = sdz_in
        sttop = sttop_in
  
        if (sdx > 20.0) sdx = sdx / 1000.0
        if (sdz > 20.0) sdz = sdz / 1000.0
        if (sttop > 20.0) sttop = sttop / 1000.0

        do k = 1, snz
        z = (k-1)*sdz
            do i = 1, snx
                r = (i-1)*sdx
                sv(i,k) = exp(-1.0*(z/sttop)**1.5)*50.0*(exp(-0.005*r) - exp(-0.1*r))
            enddo
        enddo
    end subroutine vortexwind

    subroutine vortextheta (snx,snz,sdx,sdz,sv,stheta)
        implicit none
        integer,parameter::Num=200000
        integer snx,snz
        real sdx,sdz
        real,dimension(1:snx,1:snz)::C,fy,stheta,f,partial_C,sv
        real,dimension(1:snx,1:snz)::RR,phi,phi_new,dif
        real epison
        integer cont
        if(sdx<20.0)sdx=sdx*1000.0
        if(sdz<20.0)sdz=sdz*1000.0

        open(152, file='theta.dat', form='unformatted', access='stream', status='old')
        read(152) stheta
        close(152)
        f(snx,:)=log(stheta(snx,:))  


        do k=1,snz
        do i=2,snx
            r=i*sdx
            C(i,k)=sv(i,k)*sv(i,k)/r+fcori*sv(i,k)
        enddo
        enddo
        do i=1,snx
        do k=1,snz
            if(k<snz)then
            partial_C(i,k)=(C(i,k+1)-C(i,k))/sdz
            else
            partial_C(i,k)=(C(i,k)-C(i,k-1))/sdz
            endif
        enddo
        enddo
        phi(:,:)=0.0
        epison=0.0001
        do cont=1,Num
        do k=1,snz-1
        phi(snx,k)=f(snx,k)  
        phi(:,snz)=f(snx,snz)  !
        do i=1,snx-1
            RR(i,k)=sdz*g*phi(i+1,k)+C(i,k)*sdx*phi(i,k+1)-(sdx*C(i,k)+sdz*g)*phi(i,k)-sdx*sdz*partial_C(i,k)
            phi_new(i,k)=phi(i,k)+RR(i,k)/(sdx*C(i,k)+sdz*g)
            dif(i,k)=abs(phi_new(i,k)-phi(i,k))
            phi(i,k)=phi_new(i,k)
        enddo
        enddo
        if(maxVal(dif(2:snx-1,1:snz-1))<epison)goto 111

        enddo
        !       print*,RR(2:snx-1,2:snz-1)
        111       print*,phi(2,20),cont,maxVal(dif(2:snx-1,1:snz-1))
        do k=1,snz
        do i=1,snx
            stheta(i,k)=exp(phi(i,k))
        enddo
        enddo
    end subroutine vortextheta

    subroutine vortexrho (snx,snz,sdx,sdz,sv,srho)
        implicit none
        integer,parameter::Num=200000
        integer snx,snz
        real sdx,sdz
        real,dimension(1:snx,1:snz)::C,fy,stheta,f,partial_C,sv,spres,pi,srho
        real,dimension(1:snx,1:snz)::RR,phi,phi_new,dif
        real epison
        integer cont
        open(151, file='prs.dat', form='unformatted', access='stream', status='old')
        read(151) spres
        close(151)
        open(152, file='theta.dat', form='unformatted', access='stream', status='old')
        read(152) stheta
        close(152)
        pi(snx,:)=(spres(snx,:)/(p0))**(Rd/cp)  
        srho(snx,:)=spres(snx,:)/(Rd*stheta(snx,:)*pi(snx,:))
        f(snx,:)=log(srho(snx,:))

        !
        do k=1,snz
        do i=2,snx
        r=i*sdx
        C(i,k)=sv(i,k)*sv(i,k)/r+fcori*sv(i,k)
        enddo
        enddo
        do i=1,snx
        do k=1,snz
        if(k<snz)then
        partial_C(i,k)=(C(i,k+1)-C(i,k))/sdz
        else
        partial_C(i,k)=(C(i,k)-C(i,k-1))/sdz
        endif
        enddo
        enddo
        phi(:,:)=0.0
        epison=0.00001
        do cont=1,Num
        do k=1,snz-1
        phi(snx,k)=f(snx,k)
        phi(:,snz)=phi(:,snz-1)
        do i=1,snx-1
        RR(i,k)=sdz*g*phi(i+1,k)+C(i,k)*sdx*phi(i,k+1)-(sdx*C(i,k)+sdz*g)*phi(i,k)+sdx*sdz*partial_C(i,k)
        phi_new(i,k)=phi(i,k)+RR(i,k)/(sdx*C(i,k)+sdz*g)
        dif(i,k)=abs(phi_new(i,k)-phi(i,k))
        phi(i,k)=phi_new(i,k)
        enddo
        enddo
        if(maxVal(dif(2:snx-1,1:snz-1))<epison)goto 222

        enddo
        !       print*,RR(2:snx-1,2:snz-1)
        222       print*,phi(2,20),cont,maxVal(dif(2:snx-1,1:snz-1))
        do k=1,snz
        do i=1,snx
        srho(i,k)=exp(phi(i,k))
        enddo
        enddo

    end subroutine vortexrho

    subroutine vortex
        call vortexwind(mix, mkx, dr, dz, top, bv)
        call vortextheta(mix, mkx, dr, dz, bv, bth)
        call vortexrho(mix, mkx, dr, dz, bv, rho)
            do k=1,mkx
                do i=1,mix
                    bprs(i,k)=(rho(i,k)*Rd*bth(i,k)/(p0**(Rd/cp)))**(1.0/(1-Rd/cp))
                enddo
            enddo

        close(16)!avephys Cij=(i-1)*dx
        irec=0
        open(16,file='avephys.dat',Form='unformatted',access='direct',recl=mix*4)
            do k=1,mkx
            irec=irec+1
            write(16,rec=irec)(bv(i,k),i=1,mix)
            enddo
            do k=1,mkx
            irec=irec+1
            write(16,rec=irec)(bth(i,k),i=1,mix)
            enddo
            do k=1,mkx
            irec=irec+1
            write(16,rec=irec)(rho(i,k),i=1,mix)
            enddo
            do k=1,mkx
            irec=irec+1
            write(16,rec=irec)(bprs(i,k),i=1,mix)
            enddo
    end subroutine vortex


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

function bhs()  
    implicit none
    real::z, r
    real,dimension(1:mix,1:mkx)::bhs
    ! local variables declaration
    ! core loc: (rb, zb)
    ! radius: (sigma_r, sigma_z)
    real, parameter :: rb=35e3,zb=6.5e3
    real, parameter :: sigma_r=12e3,sigma_z=5.5e3
    real, parameter :: theta_dot0 = 30.0/3600 ! K/s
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
    real, parameter::k0=-4e-4,bl=800,gamma=1.5
    ! Main computation loop
    bmmts2=0.0
    do i = 1, mix
        do k = 1, mkx
        z=(k-1)*dz
        r=(i-1)*dr
            bmmts2(i,k) = k0*exp(-(z/bl)**gamma)*exp(-(r/150e3)**gamma)*v(i,k)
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
    real, dimension(mix, mkx):: pos_uw, neg_uw

contains


function pos_agradient_wind() result(u_w)
    real :: u_w(mix, mkx)
    real :: uw_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    uw_max = 4.0      ! m/s
    rb = 35.0e3      ! m
    zb = 1.0e3       ! m
    sigma_r = 10.0e3  ! m
    sigma_z = 1.0e3  ! m
    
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
    v = 0.0  ! 初始化数组
    
    do i = 1, mix
        r = (i - 1) * dr
        shifted_r = r - shift_distance
        if (shifted_r >= 0.0) then
            do j = 1, 5  ! 处理前5层
                z = (j - 1) * dz
                term1 = exp(-0.005 * shifted_r / 1000.0)
                term2 = exp(-0.1 * shifted_r / 1000.0)
                vertical_decay = exp(-z/1000.0)**4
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
    
    rb = 0.0         ! m
    pt_max = -2.0     ! K
    zb2 = 1.5e3    ! m
    sigma_r2 = 70.0e3! m
    sigma_z2 = 1.5e3 ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            pt(i,j) = pt_max * exp(-((r-rb)/sigma_r2)**4 - ((z-zb2)/sigma_z2)**2)
                   
        end do
    end do
end function agradient_pt



end module agpert



program main    
    use forces_module
    use calc
    use ieee_arithmetic
    use agpert
    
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
    balanced_v_tend, balanced_th_tend, &
    v_tendency

    character*3  :: c3
    character*2  :: c2
    character*1  :: c1
    real rad
    ! integer,parameter:: adjust=1.35e2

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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  PartI：balanced SE calculation  !!!!!!!!!!!!!!!!!!!!!!!!!!!!
    bA=g*inverse_r/(rho*bth)*central_pdz(log(bth)) 
    bB=-2*g*inverse_r/(rho*bth)*central_pdr(log(bth))
    bC=inverse_r/(rho*bth)*(bxi*beta-GG*central_pdr(log(bth)))
    bM=central_pdr(bA)+central_pdz(bB/2)
    bN=central_pdz(bC)+central_pdr(bB/2)
    F2=central_pdr(g*hs/(bth)**2)+central_pdz(GG*hs/(bth)**2)-central_pdz(bxi*mmts/bth)
    F11=central_pdr(g*hs/(bth)**2)+central_pdz(GG*hs/(bth)**2)
    F12=-central_pdz(bxi*mmts/bth)

    inquire(file='balancedSE.dat', exist=file_exists, iostat=io_status)
    if (io_status /= 0) then
        print *, 'Error while inquiring about the file balancedSE.dat'
        stop
    end if
    
    if (.not. file_exists) then
        print *, 'Note: balancedSE.dat does not exist. Creating the file...'
        bphi = phi(bA,bB,bC,bM,bN,F2)
        bphi_u = - central_pdz(bphi)*inverse_r/rho
        bphi_w = central_pdr(bphi)*inverse_r/rho

        balanced_v_tend = -bphi_u*beta -bphi_w*pdz_bv

        open(11, file='balancedSE.dat', form='unformatted',access='direct',recl=recl_size)
        write(11, rec=1) bphi_u
        write(11, rec=2) bphi_w
        write(11, rec=3) balanced_v_tend

        bphi = phi(bA,bB,bC,bM,bN,F11)
        bphi_u = - central_pdz(bphi)*inverse_r/rho
        bphi_w = central_pdr(bphi)*inverse_r/rho

        balanced_v_tend = -bphi_u*beta -bphi_w*pdz_bv

        write(11, rec=4) bphi_u
        write(11, rec=5) bphi_w
        write(11, rec=6) balanced_v_tend

        bphi = phi(bA,bB,bC,bM,bN,F12)
        bphi_u = - central_pdz(bphi)*inverse_r/rho
        bphi_w = central_pdr(bphi)*inverse_r/rho

        balanced_v_tend = -bphi_u*beta -bphi_w*pdz_bv

        write(11, rec=7) bphi_u
        write(11, rec=8) bphi_w
        write(11, rec=9) balanced_v_tend
        close(11) 

    end if
    

    open(15, file='balancedSE.dat', form='unformatted', access='direct', recl=recl_size)
        read(15, rec=1) bu      
        read(15, rec=2) bw      
    close(15)  

    print *, 'Basic vortex prepared. End of part I.'

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  PartII：unbalanced SE calculation  !!!!!!!!!!!!!!!!!!!!!!!!!!!!
    pA=g*inverse_r/(rho*bth)*pdz_bth
    pB1=-g*inverse_r/(rho*bth)*pdr_bth
    pB2=-bxi*inverse_r/rho*pdz_bv
    pC=bxi*beta*inverse_r/rho
    pM=central_pdr(pA)+central_pdz(pB2)
    pN=central_pdz(pC)+central_pdr(pB1)
    pB=pB1+pB2

    print*, 'Starting part II...'
    print*, 'IIA. unbalanced processes (n=0: symmetric)'
    !!!!!!!!!!!!!!!!!!!!!!! n=0: symmetric agradient perturbation!!!!!!!!!!!!

    inquire(file='sym.dat', exist=file_exists, iostat=io_status)
    if (io_status /= 0) then
        print *, 'Error while inquiring about the file sym.dat'
        stop
    end if
    
    if (.not. file_exists) then
        print *, 'Note: sym.dat does not exist. Creating the file...'
        pos_uw = pos_agradient_wind()
        neg_uw = neg_agradient_wind()
        pv = pos_uw + neg_uw ! near PBL agradient winds
        pth = agradient_pt() ! agradient potential temperature

        ! forcing terms
        pdr_pv = central_pdr(pv)
        pomega=pv*inverse_r
        pzeta=pomega+pdr_pv
        pxi=2*pomega+fcori
        peta=pzeta+fcori
        pdr_pth=central_pdr(pth)
        pdz_pv=central_pdz(pv)
        pdz_pth=central_pdz(pth)
        ! main calculation of n=0
        F11=central_pdz(bxi*(bu*pzeta+bw*pdz_pv))
        F12=-central_pdr(g/bth*(bu*pdr_pth+bw*pdz_pth))

        pphi=phi(pA,pB,pC,pM,pN,F11)
        pphi_u = - central_pdz(pphi)*inverse_r/rho
        pphi_w = central_pdr(pphi)*inverse_r/rho

        v_tendency = -bu*pzeta -bw*pdz_pv -pphi_u*beta -pphi_w*pdz_bv

        open(114, file='sym.dat', form='unformatted', access='direct', recl=recl_size)
        write(114, rec=1) pphi_u
        write(114, rec=2) pphi_w
        write(114, rec=3) v_tendency
        write(114, rec=4) -bu*pzeta
        write(114, rec=5) -bw*pdz_pv
        write(114, rec=6) -pphi_u*beta
        write(114, rec=7) -pphi_w*pdz_bv
        write(114, rec=9) pv

        pphi=phi(pA,pB,pC,pM,pN,F12)
        pphi_u = - central_pdz(pphi)*inverse_r/rho
        pphi_w = central_pdr(pphi)*inverse_r/rho

        v_tendency = -pphi_u*beta -pphi_w*pdz_bv

        write(114, rec=10) pphi_u
        write(114, rec=11) pphi_w
        write(114, rec=12) v_tendency
        write(114, rec=13) pth
        close(114)

    end if
    

    
    print *, 'All the idealized analyses have been completed except for the sensitivity analysis.'



end program main
