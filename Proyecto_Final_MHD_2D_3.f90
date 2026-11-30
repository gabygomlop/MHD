PROGRAM PROYECTO_MHD_2D
IMPLICIT NONE

!====================================================================================
! PROYECTO FINAL: FLUJO MHD 2D CON PARTE TERMICA
!
! PROGRAMA 6 : SIMPLEC, malla escalonada y Gauss-TDMA.
! PROGRAMA 9 : campo magnetico de un iman cubico y fuerza de Lorentz.
! PROGRAMA 11: ecuacion de temperatura y flotacion.
!
! SISTEMA DE ECUACIONES QUE SE RESUELVE:
! 1) Continuidad: du/dx+dv/dy=0. Se satisface con la correccion de presion SIMPLEC.
! 2) Momento en x y y: calcula u y v incluyendo la fuerza de Lorentz.
! 3) Induccion: calcula el campo inducido bz producido por el movimiento del fluido.
! 4) Energia: calcula theta; Gr controla flotacion y Jo el calentamiento Joule.
!
! ORDEN NUMERICO EN CADA PASO TEMPORAL:
! Con u y v conocidas se calcula bz, despues las corrientes inducidas y la temperatura.
! Luego SIMPLEC resuelve momento y corrige P, u y v para cumplir continuidad.
! Este es un acoplamiento secuencial: la parte magnetica usa la velocidad del paso anterior.
!
! CAMBIOS RESPECTO A LA VERSION 2 (la version 2 divergia a NaN antes de it=20):
! (1) ESTABILIZACION DEL FRENADO MAGNETICO. La fuerza inducida Re*j_i x B se calcula con
!     la velocidad del paso anterior (explicita). Su tasa de frenado es del orden de
!     Ha**2*B**2 (~1e4 en la zona del iman) y con dt=1e-3 el producto tasa*dt ~ 10 > 2,
!     por lo que el esquema explicito amplificaba el error ~7 veces por paso.
!     Se suma Ha**2*Bc**2*dv en aP y Ha**2*Bc**2*u_anterior*dv en sP (correccion diferida):
!     el termino se vuelve implicito y en estado estacionario (u=u_anterior) ambos se
!     cancelan exactamente, asi que la solucion final NO cambia.
! (2) DETECCION DE NaN con ANY(u1/=u1). MAX(Div,NaN) no detectaba el NaN en gfortran.
! (3) CRITERIO DE ESTADO ESTACIONARIO: el ciclo temporal termina cuando el cambio
!     maximo de u y v entre pasos es menor que tol_est.
! (4) ARCHIVO historial.txt (it, t, iteraciones SIMPLEC, Div, max|u|, max|v|, cambio)
!     para la seccion de verificacion del reporte.
! (5) POST-PROCESO: perfiles v(x,0) y v(0,y), Nusselt en la pared caliente y balance
!     de energia (calor que entra, sale y generacion Joule).
!====================================================================================

! DECLARACION DE VARIABLES
CHARACTER*50 itchar
INTEGER i, j, nx, ny, ei, ej, it, itmax, nsave
INTEGER maxiter, maxiter_SIMPLEC, counter

REAL*4 x0, xl, y0, yl, dx, dy, dv
REAL*4 Se, Sw, Sn, Ss
REAL*4 time, dt, tolerance, residual, Div
REAL*4 ue, uw, vn, vs, dbkx, dbky, den
REAL*4 Bc, thetac, FJoule
REAL*4 Kmag, dmax, tol_est, Nu, Qin, Qout, QJ, vaxis
! Kmag: coeficiente de estabilizacion Ha**2*Bc**2 (cambio 1).
! dmax: cambio maximo de u y v entre dos pasos; tol_est: tolerancia de estado estacionario.
! Nu, Qin, Qout, QJ: Nusselt y terminos del balance de energia (post-proceso).
! Bc: campo magnetico interpolado en la cara donde se calcula u o v.
! thetac: temperatura interpolada en la cara de v para calcular la flotacion.
! FJoule: fuente de calor producida por la corriente electrica.

! PARAMETROS ADIMENSIONALES
REAL*4 Re, Ha, Nmag, gamma
REAL*4 Pr, Gr, Jo, gammaT
REAL*4 dc, Lx_real, Ly_real
! Re: numero de Reynolds de la tesis.
! Ha: numero de Hartmann.
! Nmag: parametro de interaccion o numero de Stuart N=Ha**2/Re.
! Nmag multiplica las derivadas de bz para obtener las corrientes inducidas.
! Pr: numero de Prandtl, Pr=nu/alphaT.
! Gr: numero de Grashof. Gr=0 significa que no hay flotacion termica.
! Jo: coeficiente del calentamiento Joule.
! dc: lado del iman cubico y longitud caracteristica L, en metros.
! Lx_real, Ly_real: medidas reales del dominio en x y y, en metros.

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

! GEOMETRIA Y ADIMENSIONALIZACION DEL DOMINIO
! El recipiente mide 25 cm por 25 cm y el origen esta colocado en su centro.
! Por eso las fronteras fisicas estan a la mitad de 25 cm: -12.5 cm y +12.5 cm.
! La tesis usa x*=x/L con L igual al lado del iman; por eso se divide entre dc.
! 2.54e-2 m=2.54 cm y 25.0e-2 m=25 cm.
dc=2.54e-2
Lx_real=25.0e-2
Ly_real=25.0e-2
x0=-0.5*Lx_real/dc; xl=0.5*Lx_real/dc
y0=-0.5*Ly_real/dc; yl=0.5*Ly_real/dc

! PARAMETROS DEL CASO DE COMPARACION DE LA TESIS
Re=50.0
Ha=250.0
! N=Ha**2/Re es la relacion entre fuerza de Lorentz y fuerza de inercia.
Nmag=Ha*Ha/Re

! Parametros de la extension termica.
Pr=0.025
Gr=0.0
Jo=0.0

maxiter=1000
maxiter_SIMPLEC=100
tolerance=1.0e-5

! Con la estabilizacion (cambio 1) el caso Re=50, Ha=250 es estable con dt=1e-3 y 1e-2.
! Con dt=0.01 el estado estacionario se alcanza alrededor de t=3.
! Sin estabilizacion haria falta dt<=1e-4 y muchos mas pasos.
time=10.0
dt=0.01
nsave=50
tol_est=1.0e-6
itmax=INT(time/dt)+1

dx=(xl-x0)/FLOAT(nx)
dy=(yl-y0)/FLOAT(ny)

Se=dy; Sw=dy
Sn=dx; Ss=dx
dv=dx*dy

! COEFICIENTES DE DIFUSION ADIMENSIONALES
! Con la escala viscosa de la tesis, la difusion de momento tiene coeficiente uno.
gamma=1.0
! Como Pr=nu/alphaT, entonces alphaT/nu=1/Pr en la ecuacion de energia.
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

! B0z_Field es la subrutina del Programa 9 y trabaja con medidas fisicas en metros:
! dc, la separacion d y las coordenadas que recibe deben tener la misma unidad.
! La malla principal usa x*=x/dc; por eso dc*xc y dc*yc recuperan x y y en metros
! solamente durante el calculo del iman. Despues todo el solver sigue adimensional.
CALL B0z_Field(nx,ny,dc,dc*xc,dc*yc,B)

! La tesis usa B*=B/Bm. MAXVAL(ABS(B)) representa el campo maximo Bm.
B=B/MAXVAL(ABS(B))

! DERIVADAS DEL CAMPO APLICADO
! La ecuacion de induccion necesita dB/dx y dB/dy. Se calculan en los centros
! mediante diferencias centrales de segundo orden.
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

! Se escribe B0.txt para revisar la distribucion del campo antes de iniciar el flujo.
CALL WriteScalarField2D('B',0,B,xc,yc,nx,ny)

! ARCHIVOS PARA ANIMACION EN GNUPLOT
! Aqui solo se escriben las instrucciones generales. Dentro del ciclo temporal
! se agregan los nombres de los archivos de velocidad y temperatura.
OPEN(20,FILE='anim_vel.gnp',STATUS='REPLACE')
WRITE(20,*) 'set xrange[',x0,':',xl,']; set yrange[',y0,':',yl,']'
WRITE(20,*) 'set size square; set xlabel "x/L"; set ylabel "y/L"'

OPEN(21,FILE='anim_theta.gnp',STATUS='REPLACE')
WRITE(21,*) 'set xrange[',x0,':',xl,']; set yrange[',y0,':',yl,']'
WRITE(21,*) 'set size square; set view map; set pm3d map'

! Historial de convergencia para la seccion de verificacion.
OPEN(22,FILE='historial.txt',STATUS='REPLACE')
WRITE(22,*) '# it  t  SIMPLEC  Div  max|u|  max|v|  cambio_max'

!====================================================================================
! INICIO DEL CICLO TEMPORAL
!====================================================================================

DO it=1,itmax

    !================================================================================
    ! CAMPO MAGNETICO INDUCIDO bz
    ! Ecuacion 2.37 de la tesis:
    ! Laplaciano(bz)=u*dB/dx+v*dB/dy.
    ! Va antes de momento porque la fuerza de Lorentz necesita primero jxi y jyi.
    ! En este acoplamiento secuencial se usan u y v del paso temporal anterior.
    !================================================================================

    ! P, B, bz y theta estan en centros, pero u y v estan en caras staggered.
    ! Se interpolan a uc y vc para que todos los terminos de induccion coincidan
    ! en el centro del mismo volumen de control.
    CALL interpolateToNodesUs(uc,u,nx,ny)
    CALL interpolateToNodesVs(vc,v,nx,ny)

    ! Se limpian los coeficientes antes de armar una ecuacion nueva.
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

    ! CONDICIONES DE FRONTERA MAGNETICAS
    ! Se supone bz=0 en las cuatro paredes, igual que en el modelo 2D del reporte.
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
    ! Ecuacion 2.38 de la tesis:
    ! jxi=N*dbz/dy y jyi=-N*dbz/dx, con N=Ha**2/Re.
    ! Estas corrientes se necesitan para formar jxB en las ecuaciones de momento.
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

    ! Las corrientes anteriores estan en caras. Se promedian al centro solamente
    ! para escribir resultados y calcular la fuente de calentamiento Joule.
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
    ! Ecuacion: dtheta/dt+u*dtheta/dx+v*dtheta/dy=
    !           (1/Pr)*Laplaciano(theta)+fuente Joule.
    ! Se resuelve como un escalar antes del ciclo SIMPLEC. Con Gr=0 la temperatura
    ! no modifica el flujo; cuando Gr>0, thetac entra en el momento vertical.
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

        FJoule=Jo*((1.0+jxc(i,j))**2+jyc(i,j)**2)
        sP(i,j)=theta(i,j)*dv/dt+FJoule*dv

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
    ! SIMPLEC acopla presion y velocidad. Primero predice u y v con una presion
    ! provisional; despues obtiene Pp y corrige los tres campos para satisfacer
    ! la ecuacion de continuidad.
    !================================================================================

    Div=1.0
    counter=1

    DO WHILE((counter .LT. maxiter_SIMPLEC) .AND. (Div .GT. tolerance))

        !============================================================================
        ! ECUACION DE MOMENTO EN u
        ! Calcula la velocidad horizontal en las caras verticales de la malla.
        ! Incluye: termino temporal, adveccion, difusion, presion y Lorentz en x.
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

            ! B esta en centros y u en una cara vertical. Bc lleva B a esa cara.
            ! Fuerza de Lorentz en x: Re*jyi*B.
            Bc=0.5*(B(i,j)+B(i+1,j))
            sP(i,j)=u(i,j)*dv/dt-(P(i+1,j)-P(i,j))*dv/dx
            sP(i,j)=sP(i,j)+Re*jyi(i,j)*Bc*dv

            ! CAMBIO 1: estabilizacion del frenado magnetico (correccion diferida).
            ! Implicito en aP, se compensa en sP con u del paso anterior.
            Kmag=Ha*Ha*Bc*Bc
            aP(i,j)=aP(i,j)+Kmag*dv
            sP(i,j)=sP(i,j)+Kmag*u(i,j)*dv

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
        ! Calcula la velocidad vertical en las caras horizontales de la malla.
        ! Incluye el termino -Re*(1+jxi)*B; el 1 es la corriente aplicada en +x.
        ! Si Gr>0 tambien incluye la flotacion termica Gr*theta.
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
            ! Bc y thetac interpolan B y theta desde los centros hasta la cara de v.
            Bc=0.5*(B(i,j)+B(i,j+1))
            thetac=0.5*(theta(i,j)+theta(i,j+1))

            sP(i,j)=v(i,j)*dv/dt-(P(i,j+1)-P(i,j))*dv/dy
            sP(i,j)=sP(i,j)-Re*(1.0+jxi(i,j))*Bc*dv

            ! Flotacion termica. Con Gr=0 este termino vale cero.
            sP(i,j)=sP(i,j)+Gr*thetac*dv

            ! CAMBIO 1: estabilizacion del frenado magnetico, igual que en u.
            Kmag=Ha*Ha*Bc*Bc
            aP(i,j)=aP(i,j)+Kmag*dv
            sP(i,j)=sP(i,j)+Kmag*v(i,j)*dv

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
        ! Esta seccion representa la ecuacion de conservacion de masa.
        ! La presion no tiene una ecuacion independiente: Pp se obtiene al exigir
        ! que las velocidades corregidas cumplan du/dx+dv/dy=0 en cada volumen.
        ! Despues se actualizan P=P+Pp y las velocidades con gradientes de Pp.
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

            ! Desbalance de masa: flujo que entra menos flujo que sale.
            ! Cuando SIMPLEC converge, este termino debe tender a cero.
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

        ! CAMBIO 2: MAX(Div,NaN) puede ignorar el NaN; se revisan los campos completos.
        IF (ANY(u1 /= u1) .OR. ANY(v1 /= v1) .OR. (Div /= Div)) THEN
            WRITE(*,*) 'NaN detectado en it=',it,' SIMPLEC=',counter
            STOP
        END IF

        counter=counter+1

    END DO

    ! CAMBIO 3: cambio maximo entre pasos para detectar el estado estacionario.
    dmax=MAX(MAXVAL(ABS(u1-u)),MAXVAL(ABS(v1-v)))

    ! Las velocidades corregidas pasan a ser las actuales.
    u=u1; v=v1

    P(0,1:ny)=P(1,1:ny)
    P(nx+1,1:ny)=P(nx,1:ny)
    P(:,0)=P(:,1)
    P(:,ny+1)=P(:,ny)

    WRITE(*,'(A,I6,A,I4,A,ES12.4,A,ES12.4)') 'it=',it,' SIMPLEC=',counter, &
                                            ' Div=',Div,' cambio=',dmax
    ! CAMBIO 4: historial de convergencia.
    WRITE(22,'(I7,F10.4,I5,4ES14.5)') it,it*dt,counter,Div, &
                                      MAXVAL(ABS(u)),MAXVAL(ABS(v)),dmax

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

    ! CAMBIO 3: condicion de terminacion por estado estacionario.
    IF ((it .GT. 10) .AND. (dmax .LT. tol_est)) THEN
        WRITE(*,*) 'Estado estacionario alcanzado en it=',it,' t=',it*dt
        EXIT
    END IF

END DO

CLOSE(20)
CLOSE(21)
CLOSE(22)

!====================================================================================
! POST-PROCESO (CAMBIO 5)
!====================================================================================

CALL interpolateToNodesUs(uc,u,nx,ny)
CALL interpolateToNodesVs(vc,v,nx,ny)
CALL WriteVectorField('vel',0,uc,vc,xc,yc,nx,ny)
CALL WriteScalarField2D('theta',0,theta,xc,yc,nx,ny)
CALL WriteScalarField2D('bz',0,bz,xc,yc,nx,ny)
CALL WriteScalarField2D('P',0,P,xc,yc,nx,ny)
CALL WriteScalarField2D('jx',0,jxc,xc,yc,nx,ny)
CALL WriteScalarField2D('jy',0,jyc,xc,yc,nx,ny)

! Perfil v(x,0): con ny par, y=0 es justo una cara de v (j=ny/2).
OPEN(23,FILE='perfil_v_eje_x.txt',STATUS='REPLACE')
WRITE(23,*) '# x/L   v(x,0)'
DO i=1,nx
    WRITE(23,*) xc(i), v(i,ny/2)
END DO
CLOSE(23)

! Perfil v(0,y): con nx par, x=0 es una cara vertical; se promedian las dos v vecinas.
OPEN(24,FILE='perfil_v_eje_y.txt',STATUS='REPLACE')
WRITE(24,*) '# y/L   v(0,y)'
DO j=0,ny
    vaxis=0.5*(v(nx/2,j)+v(nx/2+1,j))
    WRITE(24,*) y(j), vaxis
END DO
CLOSE(24)

! Nusselt promedio en la pared oeste (caliente, theta=1).
! La pared esta a dx/2 del primer centro: dtheta/dx=(theta(1,j)-1)/(dx/2).
! Se normaliza con el ancho del dominio W=xl-x0, de modo que conduccion pura da Nu=1.
Nu=0.0
Qin=0.0
DO j=1,ny
    Qin=Qin-gammaT*(theta(1,j)-1.0)/(0.5*dx)*dy
END DO
Nu=Qin/gammaT/(yl-y0)*(xl-x0)

! Calor que sale por la pared este (fria, theta=0).
Qout=0.0
DO j=1,ny
    Qout=Qout-gammaT*(0.0-theta(nx,j))/(0.5*dx)*dy
END DO

! Generacion Joule integrada en el volumen.
QJ=0.0
DO i=1,nx
DO j=1,ny
    QJ=QJ+Jo*((1.0+jxc(i,j))**2+jyc(i,j)**2)*dv
END DO
END DO

WRITE(*,*) 'max|u|=',MAXVAL(ABS(u)),' max|v|=',MAXVAL(ABS(v))
WRITE(*,*) 'Nusselt pared caliente (conduccion pura = 1):',Nu
WRITE(*,*) 'Calor que entra (oeste) Qin =',Qin
WRITE(*,*) 'Calor que sale (este)   Qout=',Qout
WRITE(*,*) 'Generacion Joule        QJ  =',QJ
IF (ABS(Qin+QJ) .GT. 0.0) WRITE(*,*) 'Error del balance (%) =', &
                          100.0*ABS(Qout-Qin-QJ)/ABS(Qin+QJ)

END PROGRAM PROYECTO_MHD_2D

!====================================================================================
! SUBRUTINAS UTILIZADAS EN LOS PROGRAMAS DE CLASE
! MESH_1D, TDMA, lineX_2D, lineY_2D, calcResidual, Gauss_TDMA2D,
! escritura e interpolaciones conservan el procedimiento del Programa 6.
! B0z_Field conserva el procedimiento y el iman cubico del Programa 9.
! Solo se ordeno el formato y se agregaron IMPLICIT NONE y STATUS='REPLACE'
! donde ayudan a detectar errores o evitar mezclar resultados de corridas anteriores.
! Los indices bi=bj=1 de lineX_2D y lineY_2D se escribieron directamente como 1.
! Estos cambios no modifican las ecuaciones ni el metodo numerico de las subrutinas.
!====================================================================================

! Crea las caras x y los centros xc de una malla uniforme unidimensional.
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

! Resuelve un sistema tridiagonal mediante el algoritmo TDMA.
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

! Realiza un barrido TDMA en la direccion x para una ecuacion bidimensional.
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

! Realiza un barrido TDMA en la direccion y para una ecuacion bidimensional.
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

! Calcula el residuo de la ecuacion discretizada para verificar convergencia.
REAL*4 FUNCTION calcResidual(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
IMPLICIT NONE
INTEGER ei,ej,i,j,nx,ny
REAL*4 phi(0:ei+1,0:ej+1)
REAL*4 aP(nx,ny),aE(nx,ny),aW(nx,ny),aN(nx,ny),aS(nx,ny),sP(nx,ny)
REAL*4 acum(ei,ej),residual,NINV

acum=0.0
NINV=1.0/FLOAT(ei*ej)

DO i=1,ei
DO j=1,ej
    acum(i,j)=aE(i,j)*phi(i+1,j)+aW(i,j)*phi(i-1,j)+ &
              aN(i,j)*phi(i,j+1)+aS(i,j)*phi(i,j-1)+ &
              sP(i,j)-aP(i,j)*phi(i,j)
END DO
END DO

residual=SQRT(NINV*SUM(acum*acum))
calcResidual=residual

END FUNCTION calcResidual

!------------------------------------------------------------------------------------

! Alterna barridos en x y y hasta alcanzar la tolerancia o max_iter.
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

DO WHILE((count_iter .LE. max_iter) .AND. (residual .GT. tolerance))
    CALL lineX_2D(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
    CALL lineY_2D(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
    residual=calcResidual(phi,ei,ej,aP,aE,aW,aN,aS,sP,nx,ny)
    count_iter=count_iter+1
END DO

END SUBROUTINE Gauss_TDMA2D

!------------------------------------------------------------------------------------

! Escribe un campo escalar como columnas x, y y T para graficar en Gnuplot.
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

! Interpola u desde sus caras verticales hasta los centros de los volumenes.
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

! Interpola v desde sus caras horizontales hasta los centros de los volumenes.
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

! Escribe x, y, u y v en un mismo archivo para graficar el campo vectorial.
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
DO i=0,nx+1
    DO j=0,ny+1
        WRITE(11,*) xc(i),yc(j),uc(i,j),vc(i,j)
    END DO
    WRITE(11,*) ''
END DO
CLOSE(11)

END SUBROUTINE WriteVectorField

!====================================================================================
! CAMPO MAGNETICO DE UN IMAN CUBICO: MISMA SUBRUTINA DEL PROGRAMA 9
! Calcula Bz sumando la contribucion analitica de las ocho esquinas del iman.
! Todas las longitudes que recibe esta subrutina deben estar en metros.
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
