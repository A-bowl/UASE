!==============================================================================
! Sensitivity Analysis of Idealized Tropical Cyclones Using the UASE Framework
!
! Authors: Ruicong Qin and Zhanhong Ma
!
! Description:
!   This program investigates the sensitivity of tropical cyclone secondary
!   circulation and the associated tangential wind and potential temperature
!   tendencies to prescribed axisymmetric unbalanced perturbations.
!
!   Idealized supergradient and subgradient wind perturbations can be
!   prescribed at different radial locations and vertical levels.
!   The induced secondary circulation is diagnosed by numerically solving
!   the streamfunction equation within the UASE framework.
!
! Input files:
!   avephys.dat     : Background axisymmetric atmospheric fields.
!   balanced_se.dat : Balanced secondary circulation.
!
! Output file:
!   dual_Vag.dat    : Diagnostic results stored in the following order:
!                     Record 1 - Perturbation radial velocity (m/s)
!                     Record 2 - Perturbation vertical velocity (m/s)
!                     Record 3 - Prescribed agradient wind (m/s)
!                     Record 4 - Tangential wind tendency (m/s^2)
!                     Record 5 - Potential temperature tendency (K/s)
!
! Notes:
!   Users may modify the amplitude, location, spatial distribution, and
!   combination of the prescribed perturbations in the agpert module
!   to conduct customized sensitivity experiments.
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
    open(16,file='avephys.dat', &
        form='unformatted', access='direct', &
        recl=mix*4, status='old', action='read')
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

    open(15, file='balancedSE.dat', &
        form='unformatted', access='direct', &
        recl=recl_size, status='old', action='read')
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
    real, dimension(mix, mkx):: pos_bl, neg_bl, pos_ml, neg_ml, ag_v, &
    upl
    real, dimension(mix, mkx) :: ag_pt, ag_prs

contains


function pos_agradient_wind() result(u_w)
    real :: u_w(mix, mkx)
    real :: uw_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    uw_max = 2.0      ! m/s
    rb = 35.0e3      ! m
    zb = 1e3       ! m
    sigma_r = 5.0e3  ! m
    sigma_z = 1e3  ! m
    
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
    v = 0.0  ! 
    
    do i = 1, mix
        r = (i - 1) * dr
        shifted_r = r - shift_distance
        if (shifted_r >= 0.0) then
            do j = 1, 5  ! 
                z = (j - 1) * dz
                term1 = exp(-0.01 * shifted_r / 1000.0)
                term2 = exp(-0.1 * shifted_r / 1000.0)
                vertical_decay = exp(-z/1000.0)**2
                v(i,j) = -5 * (term1 - term2) * vertical_decay
            end do
        end if
    end do
end function neg_agradient_wind


function midlevel_subgradient() result(vag)
    real :: vag(mix, mkx)
    real :: uw_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    uw_max = -1.0      ! m/s
    rb = 35.0e3      ! m
    zb = 3e3       ! m
    sigma_r = 5.0e3  ! m
    sigma_z = 1e3  ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            vag(i,j) = uw_max * exp(-((r-rb)/sigma_r)**2 - ((z-zb)/sigma_z)**4)
        end do
    end do
end function midlevel_subgradient


function midlevel_supergradient() result(vag)
    real :: vag(mix, mkx)
    real :: uw_max, rb, zb, sigma_r, sigma_z
    integer :: i, j, r, z
    
    uw_max = 1.0      ! m/s
    rb = 35.0e3      ! m
    zb = 5e3       ! m
    sigma_r = 5.0e3  ! m
    sigma_z = 1e3  ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            vag(i,j) = uw_max * exp(-((r-rb)/sigma_r)**2 - ((z-zb)/sigma_z)**4)
        end do
    end do
end function midlevel_supergradient


function compute_agradient_coefficient( ) result(coeff)
! Calculation of (v - vg)/vg
! params:
!   r (real array) (km)
!   z (real array) (km)
!   mix, mkx (integer)
! return:
!   coeff (real array)

real :: coeff(mix, mkx)
real :: r_factor, z_factor
integer :: i, j, r, z
real :: core_height1, core_radius1, rw1, zw1
real :: core_height2, core_radius2, rw2, zw2
real :: coeff_upper1(mix, mkx), coeff_upper2(mix, mkx)

coeff = 0.03

! upper-level（z > 12km）
! supergradient
core_height1 = 12e3  ! km
core_radius1 = 130e3
rw1 = 70e3
zw1 = 2e3

do j = 1, mkx
    do i = 1, mix
    r = dr * (i - 1)
    z = dz * (j - 1)
    r_factor = exp(-(r - core_radius1)**2 / (2.0 * rw1**2))
    z_factor = exp(-(z - core_height1)**2 / (2.0 * zw1**2))
    coeff_upper1(i,j) = 4 * r_factor * z_factor  ! 峰值4
    end do
end do
coeff = coeff + coeff_upper1

! subgradient
core_height2 = 12e3  ! km
core_radius2 = 290e3
rw2 = 70e3
zw2 = 2e3

do j = 1, mkx
    do i = 1, mix
    r = dr * (i - 1)
    z = dz * (j - 1)
    r_factor = exp(-(r - core_radius2)**2 / (2.0 * rw2**2))
    z_factor = exp(-(z - core_height2)**2 / (2.0 * zw2**2))
    coeff_upper2(i,j) = -4 * r_factor * z_factor  ! 峰值-4
    end do
end do
coeff = coeff + coeff_upper2

end function compute_agradient_coefficient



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

function agradient_prs() result(prs)
    real :: prs(mix, mkx)
    real :: prs_min, rb1, zb1, sigma_r1, sigma_z1
    real :: prs_max, rb2, zb2, sigma_r2, sigma_z2
    integer :: i, j, r, z
    
    prs_min = -30.0   ! Pa
    rb1 = 0.0         ! m
    zb1 = 5.0e3       ! m
    sigma_r1 = 10.0e3 ! m
    sigma_z1 = 8.0e3  ! m
    
    prs_max = 45.0    ! Pa
    rb2 = 35.0e3      ! m
    zb2 = 0.0         ! m
    sigma_r2 = 25.0e3 ! m
    sigma_z2 = 5.0e3  ! m
    
    do j = 1, mkx
        do i = 1, mix
            z = (j - 1) * dz
            r = (i - 1) * dr
            prs(i,j) = prs_min * exp(-((r-rb1)/sigma_r1)**2 - ((z-zb1)/sigma_z1)**2) &
                        + prs_max * exp(-((r-rb2)/sigma_r2)**2 - (abs(z-zb2)/sigma_z2))
        end do
    end do
end function agradient_prs

end module agpert


program main    
    use forces_module
    use calc
    use ieee_arithmetic
    use agpert
    
    implicit none
    integer i,j,k,orec,sigh,l,nn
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

    character*3  :: c3
    character*2  :: c2
    character*1  :: c1

    real rad
    ! integer,parameter:: adjust=1.35e2

    !!!!!!!!!!!!!!!!!!!!!!! n=0: symmetric agradient perturbation!!!!!!!!!!!!
    pos_bl = pos_agradient_wind()
    neg_bl = neg_agradient_wind()
    pos_ml = midlevel_supergradient()
    neg_ml = midlevel_subgradient()
    upl = compute_agradient_coefficient()

    ! ag_v = pos_bl + neg_bl
    ! ag_v = pos_ml+neg_ml+pos_bl+neg_bl
    ag_v = pos_ml+neg_ml+pos_bl


    ag_pt = agradient_pt()
    ag_prs = agradient_prs()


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


    pth= ag_pt 
    pprs= ag_prs
    pv  = ag_v 

    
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
    F11=central_pdz(bxi*(bu*pzeta+bw*pdz_pv))

    pphi=phi(pA,pB,pC,pM,pN,F11)
    pphi_u = - central_pdz(pphi)*inverse_r/rho
    pphi_w = central_pdr(pphi)*inverse_r/rho    

    v_tendency = -bu*pzeta -bw*pdz_pv -pphi_u*beta -pphi_w*pdz_bv
    th_tendency = -pphi_u*pdr_bth -pphi_w*pdz_bth

    open(114, file='dual_Vag.dat', form='unformatted', access='direct', recl=recl_size)
    write(114, rec=1) pphi_u
    write(114, rec=2) pphi_w
    write(114, rec=3) ag_v
    write(114, rec=4) v_tendency
    write(114, rec=5) th_tendency
    close(114)


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


end program main
