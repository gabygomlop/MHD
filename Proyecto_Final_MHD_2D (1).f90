PROGRAM PROYECTO_MHD_2D
IMPLICIT NONE

!====================================================================================
! PROYECTO FINAL: FLUJO MHD 2D CON EXTENSION TERMICA
!
! PROGRAMA 6 : SIMPLEC, malla escalonada y Gauss-TDMA.
! PROGRAMA 9 : campo magnetico de un iman cubico y fuerza de Lorentz.
! PROGRAMA 11: ecuacion de temperatura y flotacion.
!
! Se conserva la estructura de los programas de clase. Las ecuaciones de bz,
! corrientes inducidas y temperatura se calculan directamente en el programa
! principal para no agregar subrutinas nuevas.
!====================================================================================

! DECLARACION DE VARIABLES
CHARACTER*50 itchar
INTEGER i, j, nx, ny, ei, ej, it, itmax, nsave
INTEGER maxiter, maxiter_SIMPLEC, counter

REAL*4 x0, xl, y0, yl, dx, dy, dv
REAL*4 Se, Sw, Sn, Ss
REAL*4 time, dt, tolerance, residual, Div
REAL*4 ue, uw, vn, vs, dbkx, dbky, den
REAL*4 Bface, thetaface, fuenteJoule

! PARAMETROS ADIMENSIONALES
REAL*4 Re, Ha, Nmag, gamma
REAL*4 Pr, Gr, Jo, gammaT
REAL*4 dc
! Re: numero de Reynolds de la tesis.
! Ha: numero de Hartmann.
! Nmag=Ha**2/Re: coeficiente de las corrientes inducidas.
! Pr: numero de Prandtl.
! Gr: numero de Grashof. Gr=0 significa que no hay flotacion termica.
! Jo: coeficiente del calentamiento Joule.
! dc: lado del iman cubico.

! COEFICIENTES DE VOLUMEN FINITO
REAL*4, ALLOCATABLE, DIMENSION(:,:) :: aE, aW, aN, aS, aP, sP

! VARIABLES DE LA MALLA ESCALONADA
REAL*4, ALLOCATABLE, DIMENSION(:,:) :: u, u1, v, v1
REAL*4, ALLOCATABLE, DIMENSION(:,:) :: P, Pp, de, dn, uc, vc

! VARIABLES MAGNETICAS Y TERMICAS
REAL*4, ALLOCATABLE, DIMENSION(:,:) :: B, dBdx, dBdy, bz
REAL*4, ALLOCATABLE, DIMENSION(:,:) :: jxi, jyi, jxc, jyc
REAL*4, ALLOCATABLE, DIMENSION(:,:) :: theta

! COORDENADAS
REAL*4, ALLOCATABLE, DIMENSION(:) :: x, xc, y, yc

!====================================================================================
! INICIALIZACION DE VARIABLES
!====================================================================================

nx=50; ny=50

! Dominio adimensional. Lado real de la region: aproximadamente 25 cm.
! La longitud caracteristica es el lado del iman dc=2.54 cm.
dc=2.54e-2
x0=-12.5e-2/dc; xl=12.5e-2/dc
y0=-12.5e-2/dc; yl=12.5e-2/dc

! Caso de referencia del reporte.
Re=50.0
Ha=250.0
Nmag=Ha*Ha/Re

! Parametros de la extension termica.
Pr=0.025
Gr=0.0
Jo=0.0

maxiter=1000
maxiter_SIMPLEC=100
tolerance=1.0e-5

! Tiempo corto para la primera prueba. Aumentar para llegar al estado estacionario.
time=0.10
dt=0.001
nsave=20
itmax=INT(time/dt)+1

dx=(xl-x0)/FLOAT(nx)
dy=(yl-y0)/FLOAT(ny)

Se=dy; Sw=dy
Sn=dx; Ss=dx
dv=dx*dy

! En la adimensionalizacion de la tesis la difusion viscosa vale uno.
gamma=1.0
gammaT=1.0/Pr

!====================================================================================
! ALOJAMIENTO DE MEMORIA DINAMICA
!====================================================================================

ALLOCATE(aP(nx,ny),aE(nx,ny),aW(nx,ny),aN(nx,ny),aS(nx,ny),sP(nx,ny))
ALLOCATE(x(0:nx),xc(0:nx+1),y(0:ny),yc(0:ny+1))

ALLOCATE(P(0:nx+1,0:ny+1),Pp(0:nx+1,0:ny+1))
ALLOCATE(de(0:nx+1,0:ny+1),dn(0:nx+1,0:ny+1))

ALLOCATE(u(0:nx,0:ny+1),u1(0:nx,0:ny+1))
ALLOCATE(v(0:nx+1,0:ny),v1(0:nx+1,0:ny))
ALLOCATE(uc(0:nx+1,0:ny+1),vc(0:nx+1,0:ny+1))

ALLOCATE(B(0:nx+1,0:ny+1),dBdx(0:nx+1,0:ny+1))
ALLOCATE(dBdy(0:nx+1,0:ny+1),bz(0:nx+1,0:ny+1))

! jxi se guarda como v y jyi se guarda como u porque estan en las mismas caras.
ALLOCATE(jxi(0:nx+1,0:ny),jyi(0:nx,0:ny+1))
ALLOCATE(jxc(0:nx+1,0:ny+1),jyc(0:nx+1,0:ny+1))

ALLOCATE(theta(0:nx+1,0:ny+1))

!====================================================================================
! CREACION DE MALLA Y CONDICIONES INICIALES
!====================================================================================

CALL MESH_1D(nx,x0,xl,x,xc)
CALL MESH_1D(ny,y0,yl,y,yc)

u=0.0; v=0.0; u1=0.0; v1=0.0
P=0.0; Pp=0.0
de=0.0; dn=0.0

bz=0.0
jxi=0.0; jyi=0.0
jxc=0.0; jyc=0.0

theta=0.0
theta(0,:)=1.0
theta(nx+1,:)=0.0

! Todas las paredes tienen condicion de no deslizamiento.
u(0,:)=0.0; u(nx,:)=0.0
u(:,0)=0.0; u(:,ny+1)=0.0
v(0,:)=0.0; v(nx+1,:)=0.0
v(:,0)=0.0; v(:,ny)=0.0

u1=u; v1=v

!====================================================================================
! CAMPO MAGNETICO APLICADO: BASE DEL PROGRAMA 9
!====================================================================================

! Se conserva el iman cubico del Programa 9. Las coordenadas se convierten a metros.
CALL B0z_Field(nx,ny,dc,dc*xc,dc*yc,B)
B=B/MAXVAL(ABS(B))

! Gradientes del campo aplicado necesarios para la ecuacion de bz.
dBdx=0.0; dBdy=0.0

DO i=1,nx
DO j=1,ny
    dBdx(i,j)=(B(i+1,j)-B(i-1,j))/(xc(i+1)-xc(i-1))
    dBdy(i,j)=(B(i,j+1)-B(i,j-1))/(yc(j+1)-yc(j-1))
END DO
END DO

dBdx(0,:)=dBdx(1,:)
dBdx(nx+1,:)=dBdx(nx,:)
dBdy(:,0)=dBdy(:,1)
dBdy(:,ny+1)=dBdy(:,ny)

CALL WriteScalarField2D('B',0,B,xc,yc,nx,ny)

! Archivos para animacion en Gnuplot.
OPEN(20,FILE='anim_vel.gnp',STATUS='REPLACE')
WRITE(20,*) 'set xrange[',x0,':',xl,']; set yrange[',y0,':',yl,']'
WRITE(20,*) 'set size square; set xlabel "x/L"; set ylabel "y/L"'

OPEN(21,FILE='anim_theta.gnp',STATUS='REPLACE')
WRITE(21,*) 'set xrange[',x0,':',xl,']; set yrange[',y0,':',yl,']'
WRITE(21,*) 'set size square; set view map; set pm3d map'

!====================================================================================
! INICIO DEL CICLO TEMPORAL
!====================================================================================

DO it=1,itmax

    !================================================================================
    ! CAMPO MAGNETICO INDUCIDO bz
    ! Ecuacion: Laplaciano(bz)=u*dB/dx+v*dB/dy
    !================================================================================

    CALL interpolateToNodesUs(uc,u,nx,ny)
    CALL interpolateToNodesVs(vc,v,nx,ny)

    aP=0.0; aE=0.0; aW=0.0; aN=0.0; aS=0.0; sP=0.0

    ei=UBOUND(bz,1)-1
    ej=UBOUND(bz,2)-1

    DO i=1,ei
    DO j=1,ej
        aE(i,j)=Se/dx
        aW(i,j)=Sw/dx
        aN(i,j)=Sn/dy
        aS(i,j)=Ss/dy
        aP(i,j)=aE(i,j)+aW(i,j)+aN(i,j)+aS(i,j)

        ! El signo menos aparece al escribir la ecuacion en la forma aP*phi=sum+Sp.
        sP(i,j)=-(uc(i,j)*dBdx(i,j)+vc(i,j)*dBdy(i,j))*dv
    END DO
    END DO

    ! bz=0 en las cuatro paredes.
    aP(ei,1:ej)=aP(ei,1:ej)+aE(ei,1:ej)
    aE(ei,1:ej)=0.0

    aP(1,1:ej)=aP(1,1:ej)+aW(1,1:ej)
    aW(1,1:ej)=0.0

    aP(1:ei,ej)=aP(1:ei,ej)+aN(1:ei,ej)
    aN(1:ei,ej)=0.0

    aP(1:ei,1)=aP(1:ei,1)+aS(1:ei,1)
    aS(1:ei,1)=0.0

    bz(0,:)=0.0; bz(nx+1,:)=0.0
    bz(:,0)=0.0; bz(:,ny+1)=0.0

    CALL Gauss_TDMA2D(bz,ei,ej,aP,aE,aW,aN,aS,sP, &
                      nx,ny,maxiter,tolerance,residual)

    !================================================================================
    ! CORRIENTES INDUCIDAS: LEY DE AMPERE
    ! jxi=N*dbz/dy y jyi=-N*dbz/dx
    !================================================================================

    jxi=0.0; jyi=0.0
    jxc=0.0; jyc=0.0

    ! jxi se coloca en las caras horizontales igual que v.
    DO i=1,nx
    DO j=0,ny
        jxi(i,j)=Nmag*(bz(i,j+1)-bz(i,j))/(yc(j+1)-yc(j))
    END DO
    END DO

    ! jyi se coloca en las caras verticales igual que u.
    DO i=0,nx
    DO j=1,ny
        jyi(i,j)=-Nmag*(bz(i+1,j)-bz(i,j))/(xc(i+1)-xc(i))
    END DO
    END DO

    ! Corrientes en los centros para escribir resultados y calcular Joule.
    DO i=1,nx
    DO j=1,ny
        jxc(i,j)=0.5*(jxi(i,j-1)+jxi(i,j))
        jyc(i,j)=0.5*(jyi(i-1,j)+jyi(i,j))
    END DO
    END DO

    jxc(0,:)=jxc(1,:); jxc(nx+1,:)=jxc(nx,:)
    jxc(:,0)=jxc(:,1); jxc(:,ny+1)=jxc(:,ny)
    jyc(0,:)=jyc(1,:); jyc(nx+1,:)=jyc(nx,:)
    jyc(:,0)=jyc(:,1); jyc(:,ny+1)=jyc(:,ny)

    !================================================================================
    ! ECUACION DE TEMPERATURA: BASE DEL PROGRAMA 11
    ! Se resuelve como escalar antes del ciclo SIMPLEC.
    ! Con Gr=0 la temperatura no modifica el flujo MHD.
    !================================================================================

    aP=0.0; aE=0.0; aW=0.0; aN=0.0; aS=0.0; sP=0.0

    ei=UBOUND(theta,1)-1
    ej=UBOUND(theta,2)-1

    DO i=1,ei
    DO j=1,ej

        ue=u(i,j)
        uw=u(i-1,j)
        vn=v(i,j)
        vs=v(i,j-1)

        aE(i,j)=gammaT*Se/dx-0.5*ue*Se
        aW(i,j)=gammaT*Sw/dx+0.5*uw*Sw
        aN(i,j)=gammaT*Sn/dy-0.5*vn*Sn
        aS(i,j)=gammaT*Ss/dy+0.5*vs*Ss

        aP(i,j)=aE(i,j)+aW(i,j)+aN(i,j)+aS(i,j)+dv/dt

        fuenteJoule=Jo*((1.0+jxc(i,j))**2+jyc(i,j)**2)
        sP(i,j)=theta(i,j)*dv/dt+fuenteJoule*dv

    END DO
    END DO

    ! Oeste caliente theta=1 y este frio theta=0.
    aP(1,1:ej)=aP(1,1:ej)+aW(1,1:ej)
    sP(1,1:ej)=sP(1,1:ej)+2.0*aW(1,1:ej)*1.0
    aW(1,1:ej)=0.0

    aP(ei,1:ej)=aP(ei,1:ej)+aE(ei,1:ej)
    sP(ei,1:ej)=sP(ei,1:ej)+2.0*aE(ei,1:ej)*0.0
    aE(ei,1:ej)=0.0

    ! Norte y sur adiabaticos: derivada normal igual a cero.
    aP(1:ei,ej)=aP(1:ei,ej)-aN(1:ei,ej)
    aN(1:ei,ej)=0.0

    aP(1:ei,1)=aP(1:ei,1)-aS(1:ei,1)
    aS(1:ei,1)=0.0

    CALL Gauss_TDMA2D(theta,ei,ej,aP,aE,aW,aN,aS,sP, &
                      nx,ny,maxiter,tolerance,residual)

    theta(0,:)=1.0
    theta(nx+1,:)=0.0
    theta(:,0)=theta(:,1)
    theta(:,ny+1)=theta(:,ny)

    !================================================================================
    ! INICIO DEL CICLO SIMPLEC: BASE DEL PROGRAMA 6
    !================================================================================

    Div=1.0
    counter=1

    DO WHILE((counter .LT. maxiter_SIMPLEC) .AND. (Div .GT. tolerance))

        !============================================================================
        ! ECUACION DE MOMENTO EN u
        !============================================================================

        aP=0.0; aE=0.0; aW=0.0; aN=0.0; aS=0.0; sP=0.0

        ei=UBOUND(u,1)-1
        ej=UBOUND(u,2)-1

        DO i=1,ei
        DO j=1,ej

            ue=0.5*(u(i,j)+u(i+1,j))
            uw=0.5*(u(i,j)+u(i-1,j))
            vn=0.5*(v(i,j)+v(i+1,j))
            vs=0.5*(v(i,j-1)+v(i+1,j-1))

            ! Esquema central usado en la tesis.
            aE(i,j)=gamma*Se/dx-0.5*ue*Se
            aW(i,j)=gamma*Sw/dx+0.5*uw*Sw
            aN(i,j)=gamma*Sn/dy-0.5*vn*Sn
            aS(i,j)=gamma*Ss/dy+0.5*vs*Ss

            ! Alternativa UPWIND si el esquema central se vuelve inestable.
!           aE(i,j)=gamma*Se/dx-MIN(ue*Se,0.0)
!           aW(i,j)=gamma*Sw/dx+MAX(uw*Sw,0.0)
!           aN(i,j)=gamma*Sn/dy-MIN(vn*Sn,0.0)
!           aS(i,j)=gamma*Ss/dy+MAX(vs*Ss,0.0)

            aP(i,j)=aE(i,j)+aW(i,j)+aN(i,j)+aS(i,j)+dv/dt

            ! Fuerza de Lorentz en x: Re*jyi*B.
            Bface=0.5*(B(i,j)+B(i+1,j))
            sP(i,j)=u(i,j)*dv/dt-(P(i+1,j)-P(i,j))*dv/dx
            sP(i,j)=sP(i,j)+Re*jyi(i,j)*Bface*dv

        END DO
        END DO

        ! Condiciones de frontera de u para malla escalonada.
        dbkx=0.0; dbky=1.0

        ! Este
        aP(ei,1:ej)=aP(ei,1:ej)+dbkx*aE(ei,1:ej)
        sP(ei,1:ej)=sP(ei,1:ej)+(1.0+dbkx)*aE(ei,1:ej)*u(nx,1:ej)
        aE(ei,1:ej)=0.0

        ! Oeste
        aP(1,1:ej)=aP(1,1:ej)+dbkx*aW(1,1:ej)
        sP(1,1:ej)=sP(1,1:ej)+(1.0+dbkx)*aW(1,1:ej)*u(0,1:ej)
        aW(1,1:ej)=0.0

        ! Norte
        aP(1:ei,ej)=aP(1:ei,ej)+dbky*aN(1:ei,ej)
        sP(1:ei,ej)=sP(1:ei,ej)+(1.0+dbky)*aN(1:ei,ej)*u(1:ei,ny+1)
        aN(1:ei,ej)=0.0

        ! Sur
        aP(1:ei,1)=aP(1:ei,1)+dbky*aS(1:ei,1)
        sP(1:ei,1)=sP(1:ei,1)+(1.0+dbky)*aS(1:ei,1)*u(1:ei,0)
        aS(1:ei,1)=0.0

        ! Coeficiente SIMPLEC para corregir u.
        de=0.0
        DO i=1,ei
        DO j=1,ej
            den=aP(i,j)-aE(i,j)-aW(i,j)-aN(i,j)-aS(i,j)
            IF (ABS(den) .LT. 1.0e-12) den=SIGN(1.0e-12,den+1.0e-20)
            de(i,j)=Se/den
        END DO
        END DO

        u1=u
        CALL Gauss_TDMA2D(u1,ei,ej,aP,aE,aW,aN,aS,sP, &
                          nx,ny,maxiter,tolerance,residual)

        !============================================================================
        ! ECUACION DE MOMENTO EN v
        !============================================================================

        aP=0.0; aE=0.0; aW=0.0; aN=0.0; aS=0.0; sP=0.0

        ei=UBOUND(v,1)-1
        ej=UBOUND(v,2)-1

        DO i=1,ei
        DO j=1,ej

            ue=0.5*(u(i,j)+u(i,j+1))
            uw=0.5*(u(i-1,j)+u(i-1,j+1))
            vn=0.5*(v(i,j)+v(i,j+1))
            vs=0.5*(v(i,j)+v(i,j-1))

            aE(i,j)=gamma*Se/dx-0.5*ue*Se
            aW(i,j)=gamma*Sw/dx+0.5*uw*Sw
            aN(i,j)=gamma*Sn/dy-0.5*vn*Sn
            aS(i,j)=gamma*Ss/dy+0.5*vs*Ss

!           aE(i,j)=gamma*Se/dx-MIN(ue*Se,0.0)
!           aW(i,j)=gamma*Sw/dx+MAX(uw*Sw,0.0)
!           aN(i,j)=gamma*Sn/dy-MIN(vn*Sn,0.0)
!           aS(i,j)=gamma*Ss/dy+MAX(vs*Ss,0.0)

            aP(i,j)=aE(i,j)+aW(i,j)+aN(i,j)+aS(i,j)+dv/dt

            ! Fuerza en y: -Re*(1+jxi)*B.
            ! El numero 1 representa la corriente aplicada en +x.
            Bface=0.5*(B(i,j)+B(i,j+1))
            thetaface=0.5*(theta(i,j)+theta(i,j+1))

            sP(i,j)=v(i,j)*dv/dt-(P(i,j+1)-P(i,j))*dv/dy
            sP(i,j)=sP(i,j)-Re*(1.0+jxi(i,j))*Bface*dv

            ! Flotacion termica. Con Gr=0 este termino vale cero.
            sP(i,j)=sP(i,j)+Gr*thetaface*dv

        END DO
        END DO

        ! Condiciones de frontera de v para malla escalonada.
        dbkx=1.0; dbky=0.0

        ! Este
        aP(ei,1:ej)=aP(ei,1:ej)+dbkx*aE(ei,1:ej)
        sP(ei,1:ej)=sP(ei,1:ej)+(1.0+dbkx)*aE(ei,1:ej)*v(nx+1,1:ej)
        aE(ei,1:ej)=0.0

        ! Oeste
        aP(1,1:ej)=aP(1,1:ej)+dbkx*aW(1,1:ej)
        sP(1,1:ej)=sP(1,1:ej)+(1.0+dbkx)*aW(1,1:ej)*v(0,1:ej)
        aW(1,1:ej)=0.0

        ! Norte
        aP(1:ei,ej)=aP(1:ei,ej)+dbky*aN(1:ei,ej)
        sP(1:ei,ej)=sP(1:ei,ej)+(1.0+dbky)*aN(1:ei,ej)*v(1:ei,ny)
        aN(1:ei,ej)=0.0

        ! Sur
        aP(1:ei,1)=aP(1:ei,1)+dbky*aS(1:ei,1)
        sP(1:ei,1)=sP(1:ei,1)+(1.0+dbky)*aS(1:ei,1)*v(1:ei,0)
        aS(1:ei,1)=0.0

        ! Coeficiente SIMPLEC para corregir v.
        dn=0.0
        DO i=1,ei
        DO j=1,ej
            den=aP(i,j)-aE(i,j)-aW(i,j)-aN(i,j)-aS(i,j)
            IF (ABS(den) .LT. 1.0e-12) den=SIGN(1.0e-12,den+1.0e-20)
            dn(i,j)=Sn/den
        END DO
        END DO

        v1=v
        CALL Gauss_TDMA2D(v1,ei,ej,aP,aE,aW,aN,aS,sP, &
                          nx,ny,maxiter,tolerance,residual)

        !============================================================================
        ! CORRECCION DE PRESION SIMPLEC
        !============================================================================

        aP=0.0; aE=0.0; aW=0.0; aN=0.0; aS=0.0; sP=0.0; Pp=0.0

        ei=UBOUND(Pp,1)-1
        ej=UBOUND(Pp,2)-1

        DO i=1,ei
        DO j=1,ej

            ue=u1(i,j)
            uw=u1(i-1,j)
            vn=v1(i,j)
            vs=v1(i,j-1)

            aE(i,j)=de(i,j)*Se
            aW(i,j)=de(i-1,j)*Sw
            aN(i,j)=dn(i,j)*Sn
            aS(i,j)=dn(i,j-1)*Ss
            aP(i,j)=aE(i,j)+aW(i,j)+aN(i,j)+aS(i,j)

            sP(i,j)=-ue*Se+uw*Sw-vn*Sn+vs*Ss

        END DO
        END DO

        ! Se fija una presion de referencia para evitar un sistema singular.
        aP(1,1)=1.0
        aE(1,1)=0.0; aW(1,1)=0.0
        aN(1,1)=0.0; aS(1,1)=0.0
        sP(1,1)=0.0

        CALL Gauss_TDMA2D(Pp,ei,ej,aP,aE,aW,aN,aS,sP, &
                          nx,ny,maxiter,tolerance,residual)

        P=P+Pp
        P(1:nx,1:ny)=P(1:nx,1:ny)-P(1,1)

        ! Correccion de u.
        DO i=1,nx-1
        DO j=1,ny
            u1(i,j)=u1(i,j)+de(i,j)*(Pp(i,j)-Pp(i+1,j))
        END DO
        END DO

        ! Correccion de v.
        DO i=1,nx
        DO j=1,ny-1
            v1(i,j)=v1(i,j)+dn(i,j)*(Pp(i,j)-Pp(i,j+1))
        END DO
        END DO

        ! Se vuelven a imponer las paredes sin deslizamiento.
        u1(0,:)=0.0; u1(nx,:)=0.0
        u1(:,0)=0.0; u1(:,ny+1)=0.0
        v1(0,:)=0.0; v1(nx+1,:)=0.0
        v1(:,0)=0.0; v1(:,ny)=0.0

        ! Divergencia despues de corregir las velocidades.
        Div=0.0
        DO i=1,nx
        DO j=1,ny
            Div=MAX(Div,ABS(-u1(i,j)*Se+u1(i-1,j)*Sw- &
                            v1(i,j)*Sn+v1(i,j-1)*Ss))
        END DO
        END DO

        IF (Div /= Div) THEN
            WRITE(*,*) 'NaN detectado en it=',it,' SIMPLEC=',counter
            STOP
        END IF

        counter=counter+1

    END DO

    ! Las velocidades corregidas pasan a ser las actuales.
    u=u1; v=v1

    P(0,1:ny)=P(1,1:ny)
    P(nx+1,1:ny)=P(nx,1:ny)
    P(:,0)=P(:,1)
    P(:,ny+1)=P(:,ny)

    WRITE(*,'(A,I6,A,I4,A,ES12.4)') 'it=',it,' SIMPLEC=',counter,' Div=',Div

    !================================================================================
    ! ESCRITURA DE RESULTADOS
    !================================================================================

    IF ((MOD(it,nsave) .EQ. 0) .OR. (it .EQ. itmax)) THEN

        CALL interpolateToNodesUs(uc,u,nx,ny)
        CALL interpolateToNodesVs(vc,v,nx,ny)

        CALL WriteVectorField('vel',it,uc,vc,xc,yc,nx,ny)
        CALL WriteScalarField2D('P',it,P,xc,yc,nx,ny)
        CALL WriteScalarField2D('bz',it,bz,xc,yc,nx,ny)
        CALL WriteScalarField2D('jx',it,jxc,xc,yc,nx,ny)
        CALL WriteScalarField2D('jy',it,jyc,xc,yc,nx,ny)
        CALL WriteScalarField2D('theta',it,theta,xc,yc,nx,ny)

        WRITE(itchar,'(I6)') it
        itchar=ADJUSTL(itchar)

        WRITE(20,*) "plot 'vel"//itchar(1:LEN_TRIM(itchar))// &
                    ".txt' u 1:2:(0.08*$3):(0.08*$4) w vec lc -1"
        WRITE(20,*) 'pause 0.20'

        WRITE(21,*) "splot 'theta"//itchar(1:LEN_TRIM(itchar))// &
                    ".txt' u 1:2:3 w pm3d"
        WRITE(21,*) 'pause 0.20'

    END IF

END DO

CLOSE(20)
CLOSE(21)

CALL interpolateToNodesUs(uc,u,nx,ny)
CALL interpolateToNodesVs(vc,v,nx,ny)
CALL WriteVectorField('vel',0,uc,vc,xc,yc,nx,ny)
CALL WriteScalarField2D('theta',0,theta,xc,yc,nx,ny)
CALL WriteScalarField2D('bz',0,bz,xc,yc,nx,ny)

END PROGRAM PROYECTO_MHD_2D

!====================================================================================
! SUBRUTINAS UTILIZADAS EN LOS PROGRAMAS DE CLASE
!====================================================================================

SUBROUTINE MESH_1D(nx,x0,xl,x,xc)
IMPLICIT NONE
INTEGER nx,i
REAL*4 dx,x0,xl
REAL*4 x(0:nx),xc(0:nx+1)

dx=1.0/FLOAT(nx)

DO i=0,nx
    x(i)=x0+FLOAT(i)*(xl-x0)*dx
END DO

xc(0)=x(0)
xc(nx+1)=x(nx)

DO i=1,nx
    xc(i)=0.5*(x(i)+x(i-1))
END DO

END SUBROUTINE MESH_1D

!------------------------------------------------------------------------------------

SUBROUTINE TDMA(x,a,b,c,d,n)
IMPLICIT NONE
INTEGER n,k
REAL*4 a(n),b(n),c(n),d(n),x(n),m

DO k=2,n
    m=a(k)/b(k-1)
    b(k)=b(k)-m*c(k-1)
    d(k)=d(k)-m*d(k-1)
END DO

x(n)=d(n)/b(n)

DO k=n-1,1,-1
    x(k)=(d(k)-c(k)*x(k+1))/b(k)
END DO

END SUBROUTINE TDMA

!------------------------------------------------------------------------------------

SUBROUTINE lineX_2D(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
IMPLICIT NONE
INTEGER ei,ej,i,j,nx,ny
REAL*4 phi(0:ei+1,0:ej+1)
REAL*4 aP(nx,ny),aE(nx,ny),aW(nx,ny),aN(nx,ny),aS(nx,ny),sP(nx,ny)
REAL*4 a(ei),b(ei),c(ei),d(ei)

DO j=1,ej
    DO i=1,ei
        a(i)=-aW(i,j)
        b(i)=aP(i,j)
        c(i)=-aE(i,j)
        d(i)=sP(i,j)+aN(i,j)*phi(i,j+1)+aS(i,j)*phi(i,j-1)
    END DO
    CALL TDMA(phi(1:ei,j),a,b,c,d,ei)
END DO

END SUBROUTINE lineX_2D

!------------------------------------------------------------------------------------

SUBROUTINE lineY_2D(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
IMPLICIT NONE
INTEGER ei,ej,i,j,nx,ny
REAL*4 phi(0:ei+1,0:ej+1)
REAL*4 aP(nx,ny),aE(nx,ny),aW(nx,ny),aN(nx,ny),aS(nx,ny),sP(nx,ny)
REAL*4 a(ej),b(ej),c(ej),d(ej)

DO i=1,ei
    DO j=1,ej
        a(j)=-aS(i,j)
        b(j)=aP(i,j)
        c(j)=-aN(i,j)
        d(j)=sP(i,j)+aE(i,j)*phi(i+1,j)+aW(i,j)*phi(i-1,j)
    END DO
    CALL TDMA(phi(i,1:ej),a,b,c,d,ej)
END DO

END SUBROUTINE lineY_2D

!------------------------------------------------------------------------------------

REAL*4 FUNCTION calcResidual(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
IMPLICIT NONE
INTEGER ei,ej,i,j,nx,ny
REAL*4 phi(0:ei+1,0:ej+1)
REAL*4 aP(nx,ny),aE(nx,ny),aW(nx,ny),aN(nx,ny),aS(nx,ny),sP(nx,ny)
REAL*4 acum,res,NINV

acum=0.0
NINV=1.0/FLOAT(ei*ej)

DO i=1,ei
DO j=1,ej
    res=aE(i,j)*phi(i+1,j)+aW(i,j)*phi(i-1,j)+ &
        aN(i,j)*phi(i,j+1)+aS(i,j)*phi(i,j-1)+ &
        sP(i,j)-aP(i,j)*phi(i,j)
    acum=acum+res*res
END DO
END DO

calcResidual=SQRT(NINV*acum)

END FUNCTION calcResidual

!------------------------------------------------------------------------------------

SUBROUTINE Gauss_TDMA2D(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny, &
                        max_iter,tolerance,residual)
IMPLICIT NONE
INTEGER ei,ej,nx,ny,count_iter,max_iter
REAL*4 phi(0:ei+1,0:ej+1)
REAL*4 aP(nx,ny),aE(nx,ny),aW(nx,ny),aN(nx,ny),aS(nx,ny),sP(nx,ny)
REAL*4 residual,tolerance

INTERFACE
    REAL*4 FUNCTION calcResidual(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
    IMPLICIT NONE
    INTEGER ei,ej,nx,ny
    REAL*4 phi(0:ei+1,0:ej+1)
    REAL*4 aP(nx,ny),aE(nx,ny),aW(nx,ny),aN(nx,ny),aS(nx,ny),sP(nx,ny)
    END FUNCTION calcResidual
END INTERFACE

count_iter=0
residual=1.0

DO WHILE((count_iter .LT. max_iter) .AND. (residual .GT. tolerance))
    CALL lineX_2D(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
    CALL lineY_2D(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
    residual=calcResidual(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
    count_iter=count_iter+1
END DO

END SUBROUTINE Gauss_TDMA2D

!------------------------------------------------------------------------------------

SUBROUTINE WriteScalarField2D(Name,kx,T,xc,yc,nx,ny)
IMPLICIT NONE
INTEGER i,j,nx,ny,kx
REAL*4 T(0:nx+1,0:ny+1),xc(0:nx+1),yc(0:ny+1)
CHARACTER*(*) Name
CHARACTER*50 txt,Filename

WRITE(txt,'(I6)') kx
txt=ADJUSTL(txt)
Filename=Name//txt(1:LEN_TRIM(txt))//'.txt'

OPEN(10,FILE=Filename(1:LEN_TRIM(Filename)),STATUS='REPLACE')
DO j=0,ny+1
    DO i=0,nx+1
        WRITE(10,*) xc(i),yc(j),T(i,j)
    END DO
    WRITE(10,*) ''
END DO
CLOSE(10)

END SUBROUTINE WriteScalarField2D

!------------------------------------------------------------------------------------

SUBROUTINE interpolateToNodesUs(uc,us,nx,ny)
IMPLICIT NONE
INTEGER nx,ny,i,j
REAL*4 us(0:nx,0:ny+1),uc(0:nx+1,0:ny+1)

uc=0.0

DO i=1,nx
DO j=0,ny+1
    uc(i,j)=0.5*(us(i-1,j)+us(i,j))
END DO
END DO

uc(0,:)=us(0,:)
uc(nx+1,:)=us(nx,:)

END SUBROUTINE interpolateToNodesUs

!------------------------------------------------------------------------------------

SUBROUTINE interpolateToNodesVs(vc,vs,nx,ny)
IMPLICIT NONE
INTEGER nx,ny,i,j
REAL*4 vs(0:nx+1,0:ny),vc(0:nx+1,0:ny+1)

vc=0.0

DO i=0,nx+1
DO j=1,ny
    vc(i,j)=0.5*(vs(i,j)+vs(i,j-1))
END DO
END DO

vc(:,0)=vs(:,0)
vc(:,ny+1)=vs(:,ny)

END SUBROUTINE interpolateToNodesVs

!------------------------------------------------------------------------------------

SUBROUTINE WriteVectorField(Name,kx,uc,vc,xc,yc,nx,ny)
IMPLICIT NONE
INTEGER i,j,nx,ny,kx
REAL*4 uc(0:nx+1,0:ny+1),vc(0:nx+1,0:ny+1)
REAL*4 xc(0:nx+1),yc(0:ny+1)
CHARACTER*(*) Name
CHARACTER*50 txt,Filename

WRITE(txt,'(I6)') kx
txt=ADJUSTL(txt)
Filename=Name//txt(1:LEN_TRIM(txt))//'.txt'

OPEN(11,FILE=Filename(1:LEN_TRIM(Filename)),STATUS='REPLACE')
DO j=0,ny+1
    DO i=0,nx+1
        WRITE(11,*) xc(i),yc(j),uc(i,j),vc(i,j)
    END DO
    WRITE(11,*) ''
END DO
CLOSE(11)

END SUBROUTINE WriteVectorField

!====================================================================================
! CAMPO MAGNETICO DE UN IMAN CUBICO: MISMA SUBRUTINA DEL PROGRAMA 9
!====================================================================================

SUBROUTINE B0z_Field(nx,ny,dc,xc,yc,Bz)
IMPLICIT NONE
INTEGER i,j,nx,ny,in,im,ik
REAL*4 x,y,z,a,b,c,d,dc,E1,xn(2),ym(2),zk(2),g
REAL*4 B0(0:nx+1,0:ny+1),Bz(0:nx+1,0:ny+1)
REAL*4 xc(0:nx+1),yc(0:ny+1)

Bz=0.0; B0=0.0

a=0.5*dc
b=0.5*dc
c=0.5*dc

xn(1)=-a; xn(2)=a
ym(1)=-b; ym(2)=b
zk(1)=-c; zk(2)=c

d=3.0e-3
E1=2.9e-2

DO in=1,2
DO im=1,2
DO ik=1,2
    DO i=0,nx+1
    DO j=0,ny+1
        x=xc(i)
        y=yc(j)
        z=c+d
        g=1.0/SQRT((x-xn(in))**2+(y-ym(im))**2+(z-zk(ik))**2)
        B0(i,j)=((-1.0)**(in+im+ik))* &
                ATAN(((x-xn(in))*(y-ym(im)))/(z-zk(ik))*g)
    END DO
    END DO
    Bz=Bz+B0
END DO
END DO
END DO

Bz=E1*Bz

END SUBROUTINE B0z_Field
