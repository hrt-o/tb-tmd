program liu2013_nn

    implicit none

    integer i1, i2, j1
    integer ios

    character(len=128) fn_eb
    character(len=10) materials(6), methods(2)
    character(len=10) point_label(20)

    double precision, parameter :: pi = 4.0d0*atan(1.0d0)
    complex(kind(0d0)), parameter :: c = (0.0d0, 1.0d0)

    integer material, method, soc
    double precision param(8), gga(8,6), lda(8,6)
    double precision a, a_gga(6), a_lda(6)
    double precision lambda, soc_param(6)

    integer, parameter :: nmax = 6
    integer, parameter :: lwork = 2*nmax - 1
    integer info, ldh, n
    double precision e(nmax), rwork(3*nmax-2)
    complex(kind(0d0)) h(nmax,nmax), work(lwork)

    integer nk, kunit, np, seg
    double precision, parameter :: gklen = 4.0d0*pi/3.0d0
    double precision, parameter :: aB = 0.529177210903d0 ! Å
    double precision point(2,20), b1(2), b2(2)
    double precision k0(2), k1(2)
    double precision x, x0, dx, dxmesh, kx, ky, kscale

    double precision alpha, beta, e_unit
    double precision e1, e2, t0, t1, t2, t11, t12, t22
    complex(kind(0d0)) h0, h1, h2, h11, h12, h22

    namelist /input/ material, method, soc, nk, kunit, np, point_label, point


! Input Parameters
    material = 0
    method = 0
    soc = 0
    nk = 0
    kunit = 0
    np = 0
    point_label = ''
    point = 0.0d0

    open(unit=31, file='input.in', status='old', action='read', iostat=ios)

    if(ios /= 0) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Cannot open input.in.'
        close(10)
        stop 1
    end if

    read(31, nml=input, iostat=ios)
    close(31)

    if(ios /= 0) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Invalid input.in.'
        close(10)
        stop 1
    end if


! Error Check
    if(material < 1 .or. material > 6) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Invalid material.'
        close(10)
        stop 1
    end if

    if(method < 1 .or. method > 2) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Invalid method.'
        close(10)
        stop 1
    end if

    if(soc < 0 .or. soc > 1) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Invalid soc.'
        close(10)
        stop 1
    end if

    if(nk <= 0) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Invalid nk.'
        close(10)
        stop 1
    end if

    if(kunit < 1 .or. kunit > 3) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Invalid kunit.'
        close(10)
        stop 1
    end if

    if(np < 2 .or. np > 20) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Invalid number of k-path points.'
        close(10)
        stop 1
    end if

    if(any(point_label(1:np) == '')) then
        open(unit=10, file='error.log', status='replace')
        write(10,*) 'Missing k-path labels.'
        close(10)
        stop 1
    end if


! File Settings
    materials = [character(len=10) :: 'MoS2', 'WS2', 'MoSe2', 'WSe2', 'MoTe2', 'WTe2']
    methods = [character(len=10) :: 'GGA', 'LDA']
    if(soc == 0) then
        fn_eb = trim(materials(material)) // '-' // trim(methods(method)) // '-nn.ebraw'
    else
        fn_eb = trim(materials(material)) // '-' // trim(methods(method)) // '-nn-soc.ebraw'
    end if


! Parameters
! Phys. Rev. B 88, 085433 (2013), Table II
! a (Å)
! Energy parameters (eV)
! e1, e2, t0, t1, t2, t11, t12, t22

    ! Lattice constants (Å)
    a_gga = (/ 3.190d0, 3.191d0, 3.326d0, 3.325d0, 3.557d0, 3.560d0 /)
    a_lda = (/ 3.129d0, 3.132d0, 3.254d0, 3.253d0, 3.472d0, 3.476d0 /)

    ! MoS2
    gga(:,1) = (/ 1.046d0, 2.104d0, -0.184d0, 0.401d0, 0.507d0, 0.218d0, 0.338d0, 0.057d0 /)
    lda(:,1) = (/ 1.238d0, 2.366d0, -0.218d0, 0.444d0, 0.533d0, 0.250d0, 0.360d0, 0.047d0 /)
    ! WS2
    gga(:,2) = (/ 1.130d0, 2.275d0, -0.206d0, 0.567d0, 0.536d0, 0.286d0, 0.384d0, -0.061d0 /)
    lda(:,2) = (/ 1.355d0, 2.569d0, -0.238d0, 0.626d0, 0.557d0, 0.324d0, 0.405d0, -0.076d0 /)
    ! MoSe2
    gga(:,3) = (/ 0.919d0, 2.065d0, -0.188d0, 0.317d0, 0.456d0, 0.211d0, 0.290d0, 0.130d0 /)
    lda(:,3) = (/ 1.001d0, 2.239d0, -0.222d0, 0.350d0, 0.488d0, 0.244d0, 0.314d0, 0.129d0 /)
    ! WSe2
    gga(:,4) = (/ 0.943d0, 2.179d0, -0.207d0, 0.457d0, 0.486d0, 0.263d0, 0.329d0, 0.034d0 /)
    lda(:,4) = (/ 1.124d0, 2.447d0, -0.242d0, 0.506d0, 0.514d0, 0.305d0, 0.353d0, 0.025d0 /)
    ! MoTe2
    gga(:,5) = (/ 0.605d0, 1.972d0, -0.169d0, 0.228d0, 0.390d0, 0.207d0, 0.239d0, 0.252d0 /)
    lda(:,5) = (/ 0.618d0, 2.126d0, -0.202d0, 0.254d0, 0.423d0, 0.241d0, 0.263d0, 0.269d0 /)
    ! WTe2
    gga(:,6) = (/ 0.606d0, 2.102d0, -0.175d0, 0.342d0, 0.410d0, 0.233d0, 0.270d0, 0.190d0 /)
    lda(:,6) = (/ 0.623d0, 2.251d0, -0.209d0, 0.388d0, 0.442d0, 0.272d0, 0.295d0, 0.200d0 /)

! Phys. Rev. B 88, 085433 (2013), Table IV
! lambda (eV)
! MoS2, WS2, MoSe2, WSe2, MoTe2, WTe2 (eV)
    soc_param = (/ 0.073d0, 0.211d0, 0.091d0, 0.228d0, 0.107d0, 0.237d0 /)

    select case(method)
    case(1)
        param = gga(:,material)
        a = a_gga(material) 
    case(2)
        param = lda(:,material)
        a = a_lda(material)
    end select

    e_unit = abs(param(3))
    param = param/e_unit
    lambda = soc_param(material)/e_unit

    e1  = param(1)
    e2  = param(2)
    t0  = param(3)
    t1  = param(4)
    t2  = param(5)
    t11 = param(6)
    t12 = param(7)
    t22 = param(8)


! Reciprocal Lattice Vectors (in units of 1/a)
    b1 = 2.0d0*pi * (/ 1.0d0, -1.0d0/sqrt(3.0d0) /)
    b2 = 2.0d0*pi * (/ 0.0d0, 2.0d0/sqrt(3.0d0) /)


! k-path Distance Unit
    select case(kunit)
    case(1)
        kscale = 2.0d0/gklen
    case(2)
        kscale = aB/a
    case(3)
        kscale = 1.0d0/a
    end select


! Output Header
    open(unit=21, file=fn_eb, status='replace')

    if(soc == 0) then
        write(21,'(A,1X,A,1X,A)') trim(materials(material)), trim(methods(method)), 'NN'
    else
        write(21,'(A,1X,A,1X,A)') trim(materials(material)), trim(methods(method)), 'NN-SOC'
    end if

    write(21,'(I0)') np

    x0 = 0.0d0

    write(21,'(A,1X,F20.12)') trim(point_label(1)), x0*kscale

    do i1 = 1, np - 1

        k0 = point(1,i1)*b1 + point(2,i1)*b2
        k1 = point(1,i1+1)*b1 + point(2,i1+1)*b2

        dx = sqrt(sum((k1 - k0)**2))
        x0 = x0 + dx

        write(21,'(A,1X,F20.12)') trim(point_label(i1+1)), x0*kscale

    end do

    write(21,*)


! Energy Band Calculation
    ldh = nmax
    n = 3*(1 + soc)

    dxmesh = gklen / dble(nk)
    x0 = 0.0d0

    do i1 = 1, np - 1

        k0 = point(1,i1)*b1 + point(2,i1)*b2
        k1 = point(1,i1+1)*b1 + point(2,i1+1)*b2

        dx = sqrt(sum((k1 - k0)**2))

        if(dx <= 1.0d-12) cycle

        seg = max(1,nint(dx / dxmesh))

        do i2 = 0, seg

            if(i2 == 0 .and. x0 > 0.0d0) cycle

            kx = k0(1) + (k1(1) - k0(1)) * dble(i2)/dble(seg)
            ky = k0(2) + (k1(2) - k0(2)) * dble(i2)/dble(seg)

            alpha = kx/2.0d0
            beta = sqrt(3.0d0)*ky/2.0d0

            h0 = 2.0d0*t0*(cos(2.0d0*alpha) + 2.0d0*cos(alpha)*cos(beta)) + e1
            h1 = -2.0d0*sqrt(3.0d0)*t2*sin(alpha)*sin(beta) + 2.0d0*c*t1*(sin(2.0d0*alpha) + sin(alpha)*cos(beta))
            h2 = 2.0d0*t2*(cos(2.0d0*alpha) - cos(alpha)*cos(beta)) + 2.0d0*sqrt(3.0d0)*c*t1*cos(alpha)*sin(beta)
            h11 = 2.0d0*t11*cos(2.0d0*alpha) + (t11 + 3.0d0*t22)*cos(alpha)*cos(beta) + e2
            h22 = 2.0d0*t22*cos(2.0d0*alpha) + (3.0d0*t11 + t22)*cos(alpha)*cos(beta) + e2
            h12 = sqrt(3.0d0)*(t22 - t11)*sin(alpha)*sin(beta) + 4.0d0*c*t12*sin(alpha)*(cos(alpha) - cos(beta))

            h = 0.0d0

            h(1,1) = h0
            h(1,2) = h1
            h(1,3) = h2
            h(2,2) = h11
            h(2,3) = h12
            h(3,3) = h22

            ! Hamiltonian with SOC
            ! Phys. Rev. B 88, 085433 (2013), Eq. (27)
            if(soc == 1) then
                h(4:6,4:6) = h(1:3,1:3)
                h(2,3) = h(2,3) + c*lambda
                h(5,6) = h(5,6) - c*lambda
            end if

            call zheev('N', 'U', n, h, ldh, e, work, lwork, rwork, info)

            if(info /= 0) then
                open(unit=10, file='error.log', status='replace')
                write(10,*) 'Error in zheev', info
                close(10)
                stop 1
            end if

            x = x0 + dx * dble(i2)/dble(seg)

            ! Output: k-path length and energy (eV)
            do j1 = 1, n
                write(21,*) x * kscale, e(j1) * e_unit
            end do

        end do

        x0 = x0 + dx

    end do

    close(21)


end program