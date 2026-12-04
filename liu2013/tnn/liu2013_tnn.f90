program liu2013_tnn

    implicit none

    integer i1, i2, j1
    integer ios

    character(len=128) fn_eb
    character(len=10) materials(6), methods(2)
    character(len=10) point_label(20)

    double precision, parameter :: pi = 4.0d0*atan(1.0d0)
    complex(kind(0d0)), parameter :: c = (0.0d0, 1.0d0)

    integer material, method, soc
    double precision param(19), gga(19,6), lda(19,6)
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
    double precision e1, e2
    double precision t0, t1, t2, t11, t12, t22
    double precision r0, r1, r2, r11, r12
    double precision u0, u1, u2, u11, u12, u22
    double precision rv1, iv1, rv2, iv2, rv12, iv12
    complex(kind(0d0)) v0, v1, v2, v11, v12, v22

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
        fn_eb = trim(materials(material)) // '-' // trim(methods(method)) // '-tnn.ebraw'
    else
        fn_eb = trim(materials(material)) // '-' // trim(methods(method)) // '-tnn-soc.ebraw'
    end if


! Parameters
! Phys. Rev. B 88, 085433 (2013), Tables II and III
! a (Å)
! Energy parameters (eV)
! e1, e2
! t0, t1, t2, t11, t12, t22
! r0, r1, r2, r11, r12
! u0, u1, u2, u11, u12, u22

    ! Lattice constants (Å)
    a_gga = (/ 3.190d0, 3.191d0, 3.326d0, 3.325d0, 3.557d0, 3.560d0 /)
    a_lda = (/ 3.129d0, 3.132d0, 3.254d0, 3.253d0, 3.472d0, 3.476d0 /)

    ! MoS2
    gga(:,1) = (/ 0.683d0, 1.707d0,-0.146d0,-0.114d0, 0.506d0, &
                  0.085d0, 0.162d0, 0.073d0, 0.060d0,-0.236d0, 0.067d0, 0.016d0, &
                  0.087d0,-0.038d0, 0.046d0, 0.001d0, 0.266d0,-0.176d0,-0.150d0 /)
    lda(:,1) = (/ 0.820d0, 1.931d0,-0.176d0,-0.101d0, 0.531d0, &
                  0.084d0, 0.169d0, 0.070d0, 0.070d0,-0.252d0, 0.084d0, 0.019d0, &
                  0.093d0,-0.043d0, 0.047d0, 0.005d0, 0.304d0,-0.192d0,-0.162d0 /)
    ! WS2
    gga(:,2) = (/ 0.717d0, 1.916d0,-0.152d0,-0.097d0, 0.590d0, &
                  0.047d0, 0.178d0, 0.016d0, 0.069d0,-0.261d0, 0.107d0,-0.003d0, &
                  0.109d0,-0.054d0, 0.045d0, 0.002d0, 0.325d0,-0.206d0,-0.163d0 /)
    lda(:,2) = (/ 0.905d0, 2.167d0,-0.175d0,-0.090d0, 0.611d0, &
                  0.043d0, 0.181d0, 0.008d0, 0.075d0,-0.282d0, 0.127d0, 0.001d0, &
                  0.114d0,-0.063d0, 0.047d0, 0.004d0, 0.374d0,-0.224d0,-0.177d0 /)
    ! MoSe2
    gga(:,3) = (/ 0.684d0, 1.546d0,-0.146d0,-0.130d0, 0.432d0, &
                  0.144d0, 0.117d0, 0.075d0, 0.039d0,-0.209d0, 0.069d0, 0.052d0, &
                  0.060d0,-0.042d0, 0.036d0, 0.008d0, 0.272d0,-0.172d0,-0.150d0 /)
    lda(:,3) = (/ 0.715d0, 1.687d0,-0.154d0,-0.134d0, 0.437d0, &
                  0.124d0, 0.119d0, 0.072d0, 0.048d0,-0.248d0, 0.090d0, 0.066d0, &
                  0.045d0,-0.067d0, 0.041d0, 0.005d0, 0.327d0,-0.194d0,-0.151d0 /)
    ! WSe2
    gga(:,4) = (/ 0.728d0, 1.655d0,-0.146d0,-0.124d0, 0.507d0, &
                  0.117d0, 0.127d0, 0.015d0, 0.036d0,-0.234d0, 0.107d0, 0.044d0, &
                  0.075d0,-0.061d0, 0.032d0, 0.007d0, 0.329d0,-0.202d0,-0.164d0 /)
    lda(:,4) = (/ 0.860d0, 1.892d0,-0.152d0,-0.125d0, 0.508d0, &
                  0.094d0, 0.129d0, 0.009d0, 0.044d0,-0.278d0, 0.129d0, 0.059d0, &
                  0.058d0,-0.090d0, 0.039d0, 0.001d0, 0.392d0,-0.224d0,-0.165d0 /)
    ! MoTe2
    gga(:,5) = (/ 0.588d0, 1.303d0,-0.226d0,-0.234d0, 0.036d0, &
                  0.400d0, 0.098d0, 0.017d0, 0.003d0,-0.025d0,-0.169d0, 0.082d0, &
                  0.051d0, 0.057d0, 0.103d0, 0.187d0,-0.045d0,-0.141d0, 0.087d0 /)
    lda(:,5) = (/ 0.574d0, 1.410d0,-0.148d0,-0.173d0, 0.333d0, &
                  0.203d0, 0.186d0, 0.127d0, 0.007d0,-0.280d0, 0.067d0, 0.073d0, &
                  0.081d0,-0.054d0, 0.008d0, 0.037d0, 0.145d0,-0.078d0, 0.035d0 /)
    ! WTe2
    gga(:,6) = (/ 0.697d0, 1.380d0,-0.109d0,-0.164d0, 0.368d0, &
                  0.204d0, 0.093d0, 0.038d0,-0.015d0,-0.209d0, 0.107d0, 0.115d0, &
                  0.009d0,-0.066d0, 0.011d0,-0.013d0, 0.312d0,-0.177d0,-0.132d0 /)
    lda(:,6) = (/ 0.675d0, 1.489d0,-0.124d0,-0.159d0, 0.362d0, &
                  0.196d0, 0.101d0, 0.044d0,-0.009d0,-0.250d0, 0.129d0, 0.131d0, &
                 -0.007d0,-0.086d0, 0.012d0,-0.020d0, 0.361d0,-0.193d0,-0.129d0 /)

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

    r0  = param(9)
    r1  = param(10)
    r2  = param(11)
    r11 = param(12)
    r12 = param(13)

    u0  = param(14)
    u1  = param(15)
    u2  = param(16)
    u11 = param(17)
    u12 = param(18)
    u22 = param(19)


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
        write(21,'(A,1X,A,1X,A)') trim(materials(material)), trim(methods(method)), 'TNN'
    else
        write(21,'(A,1X,A,1X,A)') trim(materials(material)), trim(methods(method)), 'TNN-SOC'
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

            rv1 = - 2.0d0*sqrt(3.0d0)*t2*sin(alpha)*sin(beta) &
                + 2.0d0*(r1 + r2)*sin(3.0d0*alpha)*sin(beta) &
                - 2.0d0*sqrt(3.0d0)*u2*sin(2.0d0*alpha)*sin(2.0d0*beta)
            iv1 = 2.0d0*t1*sin(alpha)*(2.0d0*cos(alpha) + cos(beta)) &
                + 2.0d0*(r1 - r2)*sin(3.0d0*alpha)*cos(beta) &
                + 2.0d0*u1*sin(2.0d0*alpha)*(2.0d0*cos(2.0d0*alpha) + cos(2.0d0*beta))
            rv2 = 2.0d0*t2*(cos(2.0d0*alpha) - cos(alpha)*cos(beta)) &
                - 2.0d0/sqrt(3.0d0)*(r1 + r2)*(cos(3.0d0*alpha)*cos(beta) - cos(2.0d0*beta)) &
                + 2.0d0*u2*(cos(4.0d0*alpha) - cos(2.0d0*alpha)*cos(2.0d0*beta))
            iv2 = 2.0d0*sqrt(3.0d0)*t1*cos(alpha)*sin(beta) &
                + 2.0d0/sqrt(3.0d0)*(r1 - r2)*sin(beta)*(cos(3.0d0*alpha) + 2.0d0*cos(beta)) &
                + 2.0d0*sqrt(3.0d0)*u1*cos(2.0d0*alpha)*sin(2.0d0*beta)
            rv12 = sqrt(3.0d0)*(t22 - t11)*sin(alpha)*sin(beta) &
                + 4.0d0*r12*sin(3.0d0*alpha)*sin(beta) &
                + sqrt(3.0d0)*(u22 - u11)*sin(2.0d0*alpha)*sin(2.0d0*beta)
            iv12 = 4.0d0*t12*sin(alpha)*(cos(alpha) - cos(beta)) &
                + 4.0d0*u12*sin(2.0d0*alpha)*(cos(2.0d0*alpha) - cos(2.0d0*beta))

            v0 = e1 + 2.0d0*t0*(2.0d0*cos(alpha)*cos(beta) + cos(2.0d0*alpha)) &
                + 2.0d0*r0*(2.0d0*cos(3.0d0*alpha)*cos(beta) + cos(2.0d0*beta)) &
                + 2.0d0*u0*(2.0d0*cos(2.0d0*alpha)*cos(2.0d0*beta) + cos(4.0d0*alpha))
            v1 = rv1 + c*iv1
            v2 = rv2 + c*iv2
            v11 = e2 + (t11 + 3.0d0*t22)*cos(alpha)*cos(beta) &
                + 2.0d0*t11*cos(2.0d0*alpha) + 4.0d0*r11*cos(3.0d0*alpha)*cos(beta) &
                + 2.0d0*(r11 + sqrt(3.0d0)*r12)*cos(2.0d0*beta) &
                + (u11 + 3.0d0*u22)*cos(2.0d0*alpha)*cos(2.0d0*beta) &
                + 2.0d0*u11*cos(4.0d0*alpha)
            v12 = rv12 + c*iv12
            v22 = e2 + (3.0d0*t11 + t22)*cos(alpha)*cos(beta) &
                + 2.0d0*t22*cos(2.0d0*alpha) &
                + 2.0d0*r11*(2.0d0*cos(3.0d0*alpha)*cos(beta) + cos(2.0d0*beta)) &
                + 2.0d0/sqrt(3.0d0)*r12*(4.0d0*cos(3.0d0*alpha)*cos(beta) - cos(2.0d0*beta)) &
                + (3.0d0*u11 + u22)*cos(2.0d0*alpha)*cos(2.0d0*beta) + 2.0d0*u22*cos(4.0d0*alpha)

            h = 0.0d0

            h(1,1) = v0
            h(1,2) = v1
            h(1,3) = v2
            h(2,2) = v11
            h(2,3) = v12
            h(3,3) = v22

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