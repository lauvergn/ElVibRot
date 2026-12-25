!===========================================================================
!===========================================================================
!This file is part of ElVibRot.
!
! MIT License
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.
!
!    Copyright 2015 David Lauvergnat [1]
!      with contributions of
!        Josep Maria Luis (optimization) [2]
!        Ahai Chen (MPI) [1,4]
!        Lucien Dupuy (CRP) [5]
!
![1]: Institut de Chimie Physique, UMR 8000, CNRS-Université Paris-Saclay, France
![2]: Institut de Química Computacional and Departament de Química,
!        Universitat de Girona, Catalonia, Spain
![4]: Maison de la Simulation USR 3441, CEA Saclay, France
![5]: Laboratoire Univers et Particule de Montpellier, UMR 5299,
!         Université de Montpellier, France
!
!    ElVibRot includes:
!        - Somme subroutines of John Burkardt under GNU LGPL license
!             http://people.sc.fsu.edu/~jburkardt/
!        - Somme subroutines of SHTOOLS written by Mark A. Wieczorek under BSD license
!             http://shtools.ipgp.fr
!        - Some subroutine of QMRPack (see cpyrit.doc) Roland W. Freund and Noel M. Nachtigal:
!             https://www.netlib.org/linalg/qmr/
!
!===========================================================================
!===========================================================================
!=============================================================
!
!      Particule-in-a-box basis set
!
!=============================================================
      SUBROUTINE sub_quadra_box(base,nosym)
      USE EVR_system_m
      USE mod_basis
      IMPLICIT NONE

!---------------------------------------------------------------------
!---------- variables passees en argument ----------------------------
      TYPE (basis)      :: base
      logical           :: nosym


      integer           :: ib
!---------------------------------------------------------------------
!---------------------------------------------------------------------

!---------------------------------------------------------------------
      logical            :: deriv
      real (kind=Rkind)  :: d0,d1,d2,d3
      integer            :: i,ii,k,nq
!---------------------------------------------------------------------

!----- for debuging --------------------------------------------------
      character (len=*), parameter :: name_sub='sub_quadra_box'
      logical, parameter :: debug=.FALSE.
      !logical, parameter :: debug=.TRUE.
!-----------------------------------------------------------
       nq = get_nq_FROM_basis(base)
       IF (debug) THEN
         write(out_unit,*) 'BEGINNING ',name_sub
         write(out_unit,*) 'nb,nq',base%nb,nq
       END IF
!-----------------------------------------------------------

       IF (base%nb <= 0) STOP 'ERROR nb<=0'

!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
!      test sur sub_quadra_box et nb_quadra
!----------------------------------------------------------------------------
      base%packed            = .TRUE.
      base%packed_done       = .TRUE.

      IF (base%check_nq_OF_basis) THEN
        write(out_unit,*) '    Basis: ',name_sub
        write(out_unit,*) '      nb_box',base%nb
      END IF

      IF (.NOT. base%xPOGridRep_done) THEN
        IF (base%check_nq_OF_basis) THEN
          write(out_unit,*) '      old nb_quadra',nq
          IF ( nq < base%nb ) nq = base%nb
          write(out_unit,*) '      new nb_quadra',nq
        END IF
        CALL Set_nq_OF_basis(base,nq)
        CALL alloc_xw_OF_basis(base)

        IF (nosym) THEN
          CALL gauss_box_nosym(base%x(1,:),base%w,nq)
        ELSE
          CALL gauss_box(base%x(1,:),base%w,nq)
        END IF

        base%wrho(:) = base%w(:)
        base%rho(:)  = ONE
      END IF
      base%rho(:)  = ONE


      CALL alloc_dnb_OF_basis(base)


      DO ib=1,base%nb
        base%tab_ndim_index(1,ib) = ib
        IF (debug) write(out_unit,*) 'basis, particle in a box[0,Pi]:',ib
        DO k=1,nq
          CALL d0d1d2d3box(base%x(1,k),d0,d1,d2,d3,ib)
          base%dnRGB%d0(k,ib)     = d0
          base%dnRGB%d1(k,ib,1)   = d1
          base%dnRGB%d2(k,ib,1,1) = d2
         !write(out_unit,*) ib,k,d0,d1,d2
        END DO
    END DO

    IF (base%nb == nq) THEN
        base%dnRGB%d0(:,nq) = base%dnRGB%d0(:,nq) / sqrt(TWO)
        base%dnRGB%d1(:,nq,:) = base%dnRGB%d1(:,nq,:) / sqrt(TWO)
        base%dnRGB%d2(:,nq,:,:) = base%dnRGB%d2(:,nq,:,:) / sqrt(TWO)
    END IF

!-----------------------------------------------------------
      IF (debug) THEN
        CALL RecWrite_basis(base,write_all=.TRUE.)
        write(out_unit,*) 'END ',name_sub
      END IF
!-----------------------------------------------------------

      END SUBROUTINE sub_quadra_box

  SUBROUTINE sub_quadra_box_nested_test(base)
      USE EVR_system_m
      USE mod_basis
      USE BasisMakeGrid
      IMPLICIT NONE

!---------------------------------------------------------------------
!---------- variables passees en argument ----------------------------
      TYPE (basis)      :: base


      integer           :: ib
!---------------------------------------------------------------------
!---------------------------------------------------------------------

!---------------------------------------------------------------------
      real (kind=Rkind)  :: d0,d1,d2,d3
      integer            :: i,ii,k,nq,nb,nq_max
      real (kind=Rkind), allocatable :: x_loc(:),x(:),w(:),w_loc(:)
      real (kind=Rkind), allocatable :: d0gb(:,:)

!---------------------------------------------------------------------

!----- for debuging --------------------------------------------------
      character (len=*), parameter :: name_sub='sub_quadra_box_nested_test'
      !logical, parameter :: debug=.FALSE.
      logical, parameter :: debug=.TRUE.
!-----------------------------------------------------------
       nq = get_nq_FROM_basis(base)
       nb = nq
       IF (debug) THEN
         write(out_unit,*) 'BEGINNING ',name_sub
         write(out_unit,*) 'nb,nq',base%nb,nq
       END IF
!-----------------------------------------------------------
      nq_max = nq
      allocate(x_loc(nq_max))
      allocate(w_loc(nq_max))
      allocate(x(nq))
      allocate(w(nq))
      allocate(d0gb(nb,nq))

      CALL gauss_box(x_loc,w_loc,nq_max)
      x = x_loc
      !x(:) = x_loc(2:nq_max-1)

      DO ib=1,nb
        DO k=1,nq
          CALL d0d1d2d3box(x(k),d0,d1,d2,d3,ib)
          d0gb(k,ib)     = d0
         !write(out_unit,*) ib,k,d0,d1,d2
        END DO
    END DO

    !IF (nb == nq) THEN
    !    d0gb(:,nq) = d0gb(:,nq) / sqrt(TWO)
    !END IF

    CALL Weight_OF_grid(w,d0gb,nb,nq)
!-----------------------------------------------------------
      IF (debug) THEN
        !CALL RecWrite_basis(base,write_all=.TRUE.)
        write(out_unit,*) 'END ',name_sub
      END IF
!-----------------------------------------------------------
    STOP 'coucou'
  END SUBROUTINE sub_quadra_box_nested_test

  SUBROUTINE sub_quadra_boxabNested2(Basis_nest)
    USE EVR_system_m
    USE mod_basis
    USE BasisMakeGrid

    IMPLICIT NONE
    TYPE(basis), intent(inout) :: Basis_nest
 
    TYPE(basis)                   :: Basis_temp
    real(kind=Rkind), allocatable :: x_gauss(:)
    real(kind=Rkind), allocatable :: w_gauss(:)
    real(kind=Rkind)              :: d3
    integer                       :: nq
    integer                       :: nq_theo
    integer                       :: nq_nest
    integer                       :: nq1
    integer                       :: nq2
    integer                       :: nq_gauss_median 
    integer                       :: Half_nq
    integer                       :: ib, k

    logical, parameter :: Debug = .TRUE.

    !--- Debugging options --------------------------------
    IF (Debug) THEN
      WRITE(6,*) "o o o Arguments of sub_quadra_boxabNested2:"
      WRITE(6,*) "The Basis_nest argument:"
      CALL RecWrite_basis(Basis_nest, write_all=.TRUE.)
      WRITE(6,*)
      FLUSH(6)
    END IF

    IF (Basis_nest%nb <= 0) THEN
      WRITE(6,*) "### Error constructing Basis_nest in sub_quadra_boxabNested2:"
      WRITE(6,*) "    Basis_nest%nb <= 0. Must have positive amount of basis functions."
      WRITE(6,*) "    Basis_nest%nb = ", Basis_nest%nb
      FLUSH(6)
      STOP       "### Error constructing Basis_nest in sub_quadra_boxabNested2."
    END IF 

    IF (Basis_nest%check_nq_OF_basis) THEN
      IF (MOD(Basis_nest%nq_max_Nested, 2) == 0) THEN
        WRITE(6,*) "### Error constructing Basis_nest in sub_quadra_boxabNested2:"
        WRITE(6,*) "    Basis_nest%nq_max_Nested is an even integer. Must be odd."
        WRITE(6,*) "    Basis_nest%nq_max_Nested = ", Basis_nest%nq_max_Nested 
        FLUSH(6)
        STOP       "### Error constructing Basis_nest in sub_quadra_boxabNested2."
      END IF
      IF (Basis_nest%nb > Basis_nest%nq_max_Nested) THEN
        WRITE(6,*) "### Error constructing Basis_nest in sub_quadra_boxabNested2:"
        WRITE(6,*) "    Basis_nest%nb > Basis_nest%nq_max_Nested. Cannot integrate b.fs. of order higher than the nb of gps."
        WRITE(6,*) "    Basis_nest%nb            = ", Basis_nest%nb 
        WRITE(6,*) "    Basis_nest%nq_max_Nested = ", Basis_nest%nq_max_Nested 
        FLUSH(6)
        STOP       "### Error constructing Basis_nest in sub_quadra_boxabNested2."
      END IF
    END IF
    Basis_nest%packed            = .TRUE.
    Basis_nest%packed_done       = .TRUE.

    !--- Construction of the reference Gauss grid ---------
    CALL alloc_NParray(x_gauss, [Basis_nest%nq_max_Nested], "x_gauss", "sub_quadra_boxabNested2")
    CALL alloc_NParray(w_gauss, [Basis_nest%nq_max_Nested], "w_gauss", "sub_quadra_boxabNested2")
    CALL gauss_box(x_gauss(:), w_gauss(:), Basis_nest%nq_max_Nested) ! on optimise et construit la grille de Gauss de ref de la taille a partir de laquelle la grille nested est moins avantageuse que la grille nested i.e. %nq_max_Nested
  
    IF (Debug) THEN
      WRITE(6,*) "--- Constructed Gauss reference grid:"
      WRITE(6,*) "SHAPE(x_gauss), x_gauss(:) =", SHAPE(x_gauss), x_gauss(:)
      WRITE(6,*) "SHAPE(w_gauss), w_gauss(:) =", SHAPE(w_gauss), w_gauss(:)
      WRITE(6,*); FLUSH(6)
    END IF

    !--- Construction of a first temporary nested grid ----
    CALL basis2TObasis1(basis_set1=Basis_temp, basis_set2=Basis_nest)
    nq      = get_nq_FROM_basis(Basis_nest)
    nq_theo = 2*nq - 1
    nq_nest = MIN(nq_theo, Basis_nest%nq_max_Nested)
    CALL Set_nq_OF_basis(Basis_temp, nq_nest)     ! on surdimensionne la base pour l'accorder à la théorie des quadra de Gauss dans le cas de positions imposées (à 2%nq-1 ou %nq_max_Nested).

    IF (Debug) THEN
      WRITE(6,*) "--- Construction of the first temporary nested grid."
      WRITE(6,*) "Basis_nest%nq ( = nq(A,B,l) )                                                    =", nq
      WRITE(6,*) "nq_theo       ( = 2.nq(A,B,l)-1 )                                                =", nq_theo
      WRITE(6,*) "nq_nest       ( = Basis_nest%nq = min(2.nq(A,B,l)-1, Basis_nest%nq_max_Nested) ) =", nq_nest ; FLUSH(6) 
    END IF

    CALL alloc_xw_OF_basis(Basis_temp)            ! on surdimensionne donc les tailles des x(:) et des w(:)
    IF (nq_theo >= Basis_temp%nq_max_Nested) THEN ! the full Gauss ref grid will be used here
      !--- Construction of the gps positions --------------
      nq1        = 1
      nq2        = Basis_temp%nq_max_Nested
      Basis_temp%x(1,:)  = x_gauss(nq1:nq2)       ! on construit les positions des points de la grille de la base : on prend le nb de gp qui nous interesse de la grille de GH de ref, soit tout soit juste une sous grille nested 

      !--- Construction of the gps weights ----------------
      Basis_temp%w(:)    = w_gauss(nq1:nq2)       ! here; no need to calculate again the weights: since the whole reference Gauss basis is taken, the basis and the x(:), don't change, neither the weigths.
      Basis_temp%rho(:)  = ONE
      Basis_temp%wrho(:) = Basis_temp%w(:) * Basis_temp%rho(:) ! in case of non-unitary situations to handle

      IF (Debug) THEN
        WRITE(6,*) "The full Gauss ref. grid is used."
        WRITE(6,*) "nq1, nq2 =", nq1, nq2 ; FLUSH(6)
        WRITE(6,*) "Constructed temporary nested grid:"
        WRITE(6,*) "SHAPE(Basis_temp%x),    Basis_temp%x(1,:)  =", SHAPE(Basis_temp%x),    ",", Basis_temp%x(1,:)
        WRITE(6,*) "SHAPE(Basis_temp%w),    Basis_temp%w(:)    =", SHAPE(Basis_temp%w),    ",", Basis_temp%w(:)
        WRITE(6,*) "SHAPE(Basis_temp%rho),  Basis_temp%rho(:)  =", SHAPE(Basis_temp%rho),  ",", Basis_temp%rho(:)
        WRITE(6,*) "SHAPE(Basis_temp%wrho), Basis_temp%wrho(:) =", SHAPE(Basis_temp%wrho), ",", Basis_temp%wrho(:) 
        WRITE(6,*) ; FLUSH(6)
      END IF 

    ELSE                                                   ! a nested grid of nq_nest gp will be used
      !--- Construction of the gps positions --------------
      nq_gauss_median = Basis_temp%nq_max_Nested/2 + 1     ! position index of the point at the center of the Gauss ref grid
      Half_nq         = nq_nest / 2                        ! nb of gp at each side of the center point (integer donc division entiere, on prend la partie entiere) that will be kept in the nested grid 
      nq1             = nq_gauss_median - Half_nq          ! position index of the leftmost gp
      nq2             = nq_gauss_median + Half_nq          ! position index of the rightmost gp
      Basis_nest%x(1,:) = x_gauss(nq1:nq2)                 ! on construit les positions des points de la grille de la base : on prend le nb de gp qui nous interesse de la grille de GH de ref, soit tout soit juste une sous grille nested 
     
      IF (Debug) THEN
        WRITE(6,*) "A grid nested to the Gauss ref one is used."
        WRITE(6,*) "nq_gauss_median, Half_nq, nq1, nq2 =", nq_gauss_median, Half_nq, nq1, nq2 ; FLUSH(out_unit)
        WRITE(6,*) "Constructed temporary nested grid:"
        WRITE(6,*) "SHAPE(Basis_temp%x),    Basis_temp%x(1,:)  =", SHAPE(Basis_temp%x),    ",", Basis_temp%x(1,:) ; FLUSH(6)
      END IF 

      !--- Construction of the gps weights ----------------
      Basis_temp%nb     = nq
      CALL alloc_dnb_OF_basis(Basis_temp)
      DO ib = 1, Basis_temp%nb                             ! ib le numero de la fonction de base ergo le coefficient de la variable dans la fonction sinusoidale de la f.b.
                                                           ! itere sur les f.b., les traite une par une pour boxAB (d0d1d2d3box n'evalue que la valeur d'UNE f.b. (et derivees) sur UN point de grille
      Basis_temp%tab_ndim_index(1, ib) = ib
        DO k = 1, nq_nest                                    ! k, l'indice du point de grille qur lequel evalue ib_ieme f.b. et derivees 
          CALL d0d1d2d3box(Basis_temp%x(1,k),             &
                         & Basis_temp%dnRGB%d0(k,ib),     &
                         & Basis_temp%dnRGB%d1(k,ib,1),   &
                         & Basis_temp%dnRGB%d2(k,ib,1,1), &
                         & d3,                            &
                         & ib)
        END DO
      END DO
      IF (Basis_temp%nb == nq_nest) THEN 
        Basis_temp%dnRGB%d0(:,nq_nest)     = Basis_temp%dnRGB%d0(:,nq_nest) / sqrt(TWO)
        Basis_temp%dnRGB%d1(:,nq_nest,:)   = Basis_temp%dnRGB%d1(:,nq_nest,:) / sqrt(TWO)
        Basis_temp%dnRGB%d2(:,nq_nest,:,:) = Basis_temp%dnRGB%d2(:,nq_nest,:,:) / sqrt(TWO)
      END IF

      IF (Debug) THEN
        WRITE(6,*) "Constructed virtual temporary basis to which this grid is associated:"
        WRITE(6,*) "Basis_temp%nb ( = Basis_nested%nq = nq(A,B,l) )      =", nq
        WRITE(6,*) "SHAPE(Basis_temp%dnRGB%d0(1:Basis_temp%nq, 1:Basis_temp%nb) =", SHAPE(Basis_temp%dnRGB%d0)
      WRITE(6,*) "          gp Basis_temp%x(1,gp)        Basis_temp%dnRGB%d0(gp,1) ...%d0(gp,2)              ...%d0(gp,3) ..."
      DO k = 1, MIN(3, nq_nest)
        WRITE(6,*) k, Basis_temp%x(1,k), Basis_temp%dnRGB%d0(k,1), Basis_temp%dnRGB%d0(k,2), Basis_temp%dnRGB%d0(k,3), "..."
      END DO
      WRITE(6,*) "          ." ; WRITE(6,*) "          ." ; FLUSH(6)
      END IF 

      !----------------------------------------------------
      ! First possibility of subroutine for the weights ca-
      ! -lculation:
      ! Basis_temp%rho(:) = ONE
      ! CALL Weight_OF_grid_basis(base)
      ! It does takes care of wrho(:) but doesn't initiali-
      ! se rho(:). The latter is supposed to be initialized
      ! at some other in the code, as the basis is initial-
      ! ised (since it depends on the type of the b.s..
      ! I initialised it again here at ONE just to be sure.
      !----------------------------------------------------
      ! Second possibility of sub:
      CALL Weight_OF_grid(Basis_temp%w, Basis_temp%dnRGB%d0, Basis_temp%nb, nq_nest) 
      ! It doesn't take care at all neither of the wrho(:)
      ! nor of the rho(:). Therefore it is done in what fo-
      ! llows:
      Basis_temp%rho(:)  = ONE 
      Basis_temp%wrho(:) = Basis_temp%w(:) * Basis_temp%rho(:) 
      !----------------------------------------------------

      CALL dealloc_dnb_OF_basis(Basis_temp)
      IF (Debug) THEN
        WRITE(6,*) "SHAPE(Basis_temp%w),    Basis_temp%w(:)    =", SHAPE(Basis_temp%w),    ",", Basis_temp%w(:)
        WRITE(6,*) "SHAPE(Basis_temp%rho),  Basis_temp%rho(:)  =", SHAPE(Basis_temp%rho),  ",", Basis_temp%rho(:)
        WRITE(6,*) "SHAPE(Basis_temp%wrho), Basis_temp%wrho(:) =", SHAPE(Basis_temp%wrho), ",", Basis_temp%wrho(:)
        WRITE(6,*) ; FLUSH(6)
      END IF 
    END IF

    !--- Construction of the actual nested grid and associated b.s. 
      !--- Construction of the grid -----------------------
    CALL Set_nq_OF_basis(Basis_nest, nq_nest) ! on surdimensionne la base pour l'accorder à la théorie des quadra de Gauss dans le cas de positions imposées (à 2%nq-1 ou %nq_max_Nested).

    CALL alloc_xw_OF_basis(Basis_nest)        ! on surdimensionne donc les tailles des x(:) et des w(:)
    Basis_nest%x(1,:)  = Basis_temp%x(1,:)
    Basis_nest%w(:)    = Basis_temp%w(:)    
    Basis_nest%rho(:)  = Basis_temp%rho(:)    
    Basis_nest%wrho(:) = Basis_temp%wrho(:)    

    IF (Debug) THEN
      WRITE(6,*) "--- Construction of the actual nested grid."
      WRITE(6,*) "Basis_nest%nq ( = min(2.nq(A,B,l)-1, Basis_nest%nq_max_Nested) ) =", nq_nest 
      WRITE(6,*) "Basis_nest%nb ( = nb(A,B,l) )                                    =", Basis_nest%nb ; FLUSH(6) 
    END IF

      !--- Construction of the basis fonctions -------------
    CALL alloc_dnb_OF_basis(Basis_nest)
    DO ib = 1, Basis_nest%nb                          ! ib le numero de la fonction de base ergo le coefficient de la variable dans la fonction sinusoidale de la f.b.
                                                      ! itere sur les f.b., les traite une par une pour boxAB (d0d1d2d3box n'evalue que la valeur d'UNE f.b. (et derivees) sur UN point de grille
    Basis_nest%tab_ndim_index(1, ib) = ib
      DO k=1, nq_nest                                 ! k, l'indice du point de grille qur lequel evalue ib_ieme f.b. et derivees 
        CALL d0d1d2d3box(Basis_nest%x(1,k),             &
                       & Basis_nest%dnRGB%d0(k,ib),     &
                       & Basis_nest%dnRGB%d1(k,ib,1),   &
                       & Basis_nest%dnRGB%d2(k,ib,1,1), &
                       & d3,                            &
                       & ib)
      END DO
    END DO
    IF (Basis_nest%nb == nq_nest) THEN 
      Basis_nest%dnRGB%d0(:,nq_nest)     = Basis_nest%dnRGB%d0(:,nq_nest) / sqrt(TWO)
      Basis_nest%dnRGB%d1(:,nq_nest,:)   = Basis_nest%dnRGB%d1(:,nq_nest,:) / sqrt(TWO)
      Basis_nest%dnRGB%d2(:,nq_nest,:,:) = Basis_nest%dnRGB%d2(:,nq_nest,:,:) / sqrt(TWO)
    END IF

    IF (Debug) THEN
      WRITE(6,*) "Constructed actual basis and associated nested grid:"
      WRITE(6,*) "SHAPE(Basis_nest%x),    Basis_nest%x(1,:)                   =", SHAPE(Basis_nest%x),    ",", Basis_nest%x(1,:)
      WRITE(6,*) "SHAPE(Basis_nest%w),    Basis_nest%w(:)                     =", SHAPE(Basis_nest%w),    ",", Basis_nest%w(:)
      WRITE(6,*) "SHAPE(Basis_nest%rho),  Basis_nest%rho(:)                   =", SHAPE(Basis_nest%rho),  ",", Basis_nest%rho(:)
      WRITE(6,*) "SHAPE(Basis_nest%wrho), Basis_nest%wrho(:)                  =", SHAPE(Basis_nest%wrho), ",", Basis_nest%wrho(:) 
      WRITE(6,*) "SHAPE(Basis_nest%dnRGB%d0(1:Basis_nest%nq, 1:Basis_nest%nb) =", SHAPE(Basis_nest%dnRGB%d0)
      WRITE(6,*) "          gp Basis_nest%x(1,gp)        Basis_nest%dnRGB%d0(gp,1) ...%d0(gp,2)              ...%d0(gp,3) ..."
      DO k = 1, MIN(3, nq_nest)
        WRITE(6,*) k, Basis_nest%x(1,k), Basis_nest%dnRGB%d0(k,1), Basis_nest%dnRGB%d0(k,2), Basis_nest%dnRGB%d0(k,3), "..."
      END DO
      WRITE(6,*) "          ." ; WRITE(6,*) "          ." ; FLUSH(6)
      WRITE(6,*) "          gp Basis_nest%x(1,gp)        Basis_nest%dnRGB%d1(gp,1) ...%d1(gp,2)              ...%d1(gp,3) ..."
      DO k = 1, MIN(3, nq_nest)
        WRITE(6,*) k, Basis_nest%x(1,k), Basis_nest%dnRGB%d1(k,1,1), Basis_nest%dnRGB%d1(k,2,1), Basis_nest%dnRGB%d1(k,3,1), "..."
      END DO
      WRITE(6,*) "          ." ; WRITE(6,*) "          ." ; FLUSH(6)
      WRITE(6,*) "          gp Basis_nest%x(1,gp)        Basis_nest%dnRGB%d2(gp,1) ...%d2(gp,2)              ...%d2(gp,3) ..."
      DO k = 1, MIN(3, nq_nest)
        WRITE(6,*) k, Basis_nest%x(1,k), Basis_nest%dnRGB%d2(k,1,1,1), Basis_nest%dnRGB%d2(k,2,1,1), Basis_nest%dnRGB%d2(k,3,1,1)&
&, "..."
      END DO
      WRITE(6,*) "          ." ; WRITE(6,*) "          ." ; FLUSH(6)
    END IF 

    CALL dealloc_NParray(x_gauss, "x_gauss", "sub_quadra_boxabNested2")
    CALL dealloc_NParray(w_gauss, "w_gauss", "sub_quadra_boxabNested2")
    CALL dealloc_basis(Basis_temp)

    !--- Conclusion ----------------------------------------
    IF (Debug) THEN
      WRITE(6,*) "The constructed final Basis_nest:"
      CALL RecWrite_basis(Basis_nest) ; FLUSH(out_unit)
      WRITE(6,*) ; FLUSH(6)
    END IF

  END SUBROUTINE sub_quadra_boxabNested2

 
  SUBROUTINE sub_quadra_boxabNested2_old(base)
    USE EVR_system_m
    USE mod_basis
    USE BasisMakeGrid
    IMPLICIT NONE

    !---------------------------------------------------------------------
    !---------- variables passees en argument ----------------------------
    TYPE (basis) :: base
    logical num
    real(kind=Rkind)  step
    !---------------------------------------------------------------------
    !---------------------------------------------------------------------
    logical  :: deriv
    real(kind=Rkind) :: A,B,xeq,scale,dx
    real (kind=Rkind)  :: d0,d1,d2,d3
    integer  :: nb,nq,iq,i,j,nb_nosym,nq0,dnq,nq1,nq2,nqo, ib, k, nqo_save
    real(kind=Rkind), allocatable :: x_loc(:)
    real(kind=Rkind), allocatable :: w_loc(:)


    !----- for debuging --------------------------------------------------
    integer :: err_mem,memory
    character (len=*), parameter :: name_sub='sub_quadra_boxabNested2_old'
    logical, parameter :: debug = .TRUE.
    logical, parameter :: Debug_math = .TRUE.
    !logical, parameter :: debug = .FALSE.
    !-----------------------------------------------------------
    nqo = get_nq_FROM_basis(base)
    nqo_save = nqo
    IF (debug) THEN
      write(out_unit,*) 'BEGINNING ',name_sub
      write(out_unit,*) 'nb,nq',base%nb,nqo
      flush(out_unit)
    END IF
    !-----------------------------------------------------------

    deriv = .TRUE.
    num   = .FALSE.
    step  = ZERO

    IF (base%nb <= 0) STOP 'ERROR nb<=0'

    !----------------------------------------------------------------------------
    !----------------------------------------------------------------------------
    !      test sur nb_herm et nb_quadra
    !      nb_quadra > nb_herm
    !----------------------------------------------------------------------------
    IF (base%print_info_OF_basisDP) write(out_unit,*) '    Basis: boxAB functions + Nested'
    base%packed            = .TRUE.
    base%packed_done       = .TRUE.

    IF (base%xPOGridRep_done) THEN
      write(out_unit,*) 'ERROR in ',name_sub
      write(out_unit,*) 'xPOGridRep_done=t is not possible for this basis!'
      write(out_unit,*) 'CHECK your data'
      flush(out_unit)
      STOP 'ERROR in sub_quadra_boxabNested2_old: xPOGridRep_done=t is not possible for this basis'
    END IF

    nb_nosym = base%nb ! not supposed to be needed but keep the case pair = -1 just to be sure (in case nb_nosym is used somewhere)
    
    IF (base%check_nq_OF_basis) THEN
      write(out_unit,*) '      nb_boxab',base%nb
      write(out_unit,*) '      old nb_quadra',nqo
      flush(out_unit)

      IF (mod(base%nq_max_Nested,2) == 0) THEN
        write(out_unit,*) 'ERROR in ',name_sub
        write(out_unit,*) 'nq_max_Nested must be an odd number'
        write(out_unit,*) 'nq_max_Nested',base%nq_max_Nested
        write(out_unit,*) 'CHECK your data'
        flush(out_unit)
        STOP 'ERROR in sub_quadra_boxABNested2_old: nq_max_Nested must be an odd number'
      END IF
      IF (nb_nosym > base%nq_max_Nested) THEN
        write(out_unit,*) 'ERROR in ',name_sub
        write(out_unit,*) 'nb_nosym > base%nq_max_Nested'
        write(out_unit,*) 'nb,nb_nosym',base%nb,nb_nosym
        write(out_unit,*) 'nq_max_Nested',base%nq_max_Nested
        write(out_unit,*) 'CHECK your data'
        flush(out_unit)
        STOP 'ERROR in sub_quadra_boxABNested2_old: nb_nosym > base%nq_max_Nested'
      END IF
    END IF

    nqo = 2*nqo-1

    IF (nqo >= base%nq_max_Nested) THEN
      nqo      = base%nq_max_Nested ! nombre de gp dans la plus grande grille i.e. celle de ref i.e. celle de Gauss i.e. notre grille max (donc ne doit pas depasser nq_max_Nested, qui est notre limite acceptée). C'est demande dans la nq de la NML !!! 
      nq1      = 1                  ! indice du gp de la borne gauche de la grille
      nq2      = base%nq_max_Nested ! indice du gp de la borne droite de la grille
                                    ! ici, nq1,nq2 = 1,nq_max car nqo ) la limite max de taille, on extrait donc TOUTE la grille de Gausse/la prend dans sa totalite
    ELSE
      nq0      = base%nq_max_Nested/2 + 1 ! indice du point central de la grille = le zero, pris comme l'indice median arrondi a l'unite sup
      dnq      = nqo/2                    ! le nombre de points a repartir de chaque cote du zero, on en met la moitie du nb de points total de chaque cote et on a impose que nq soit pair donc pas souci a diviser par deux
      nq1      = nq0-dnq                  !  indice du gp de la borne gauche de la grille est donc l'indice du zero moins le nb de points a mettre a gauche
      nq2      = nq0+dnq                  ! pareil a droite
      write(out_unit,*) 'nq0,dnq,nq1,nq2',nq0,dnq,nq1,nq2 ; flush(out_unit)
    ENDIF

    write(out_unit,*) '      new nb_quadra',nqo
    flush(out_unit)

    write(out_unit,*) 'base%nq_max_Nested',base%nq_max_Nested
    write(out_unit,*) 'nq,nq1,nq2',nqo,nq1,nq2
    flush(out_unit)
    !------------------------------------------------------
    ! Procedures generales, identiques pour les bases type boxAB ou HO (ou autres je suppose aussi) 
    CALL Set_nq_OF_basis(base,nqo)                                  ! Allouee au nb de points effectivement demande dans la NML, puisque c'est la base qui va effectivement etre utilisee

    CALL alloc_xw_OF_basis(base)                                    ! base%x a deux dimensions : peut etre base 2D
    CALL alloc_NParray(x_loc,[base%nq_max_Nested],"x_loc",name_sub) ! x_loc pas besoin 2 indices, juste boxab donc translation donc forcement 1D. Alloues a taille max possible, ie la grille de Gauss
    CALL alloc_NParray(w_loc,[base%nq_max_Nested],"w_loc",name_sub)
    !------------------------------------------------------

    CALL gauss_box(x_loc(:),w_loc(:),base%nq_max_Nested)            ! generation de la grande grille de ref avec nq_max_Nested gp puisque (x et w _loc ont ete alloues avec nq_max_Nested anyway) 
                                                                    ! generation des poids (w) et des abscisses (x) pour la quadrature de Gauss d'une particule dans une boite [0,pi]
    ! CALL gauss_box(base%x(1,:),base%w,nq) 
    ! CALL hercom(base%nq_max_Nested,x_loc(:),w_loc(:))             ! generation de la grande grille de ref i.e. de Gausse-Hermite avec nq_max_Nested gp.

    base%x(1,:) = x_loc(nq1:nq2)                                    ! exctraction des points d'interet de la grille centres en 0 i.e. la sous-grille nested a la grande grille de Gauss. On a bien nqo gp provenant des nq_max_Nested gp de la grille de Gauss i.e. x_loc. On laisse la 2e dimension tranquille, on n'a qu'une base 1D ici 
    IF (debug) THEN
      write(out_unit,*) 'new x(:)',base%nb,nqo,base%x
      flush(out_unit)
    END IF

    !------------------------------------------------------
    ! Traite dans le IF-END IF suivant en fait
    ! base%w(:)    = w_loc(nq1:nq2) ! un ajout pour la ligne suivnate 
    ! base%wrho(:) = base%w(:)      ! un ajout de sub_quadra_box 
    !------------------------------------------------------
    base%rho(:)  = ONE

    !--- Weights calculation and calcul des valeurs des f.b.  et des derivees en chaque gp
    nb = base%nb                               ! save nb in a temprary variable
    base%nb = nb_nosym                         ! Rq: on a ligne nb_nosym = base%nb un peu plus haut, et nb_nosym pas change entre temps : supprimer
    write(out_unit,*) 'nb (nb_nosym)',base%nb
    deriv = .FALSE.                            ! not used here
    IF (nqo < base%nq_max_Nested) THEN         ! Dans ce cas, il faut enlever des points par rapport a la grande grille de Gauss, autrement dit, calculer les derivees sur moins de gp que nqmaxNested
      CALL alloc_dnb_OF_basis(base)            ! Procedure generique : il y a la meme au meme endroit dans sub_quadra_box, pas a changer
      DO ib=1,base%nb                          ! ib le numero de la fonction de base ergo le coefficient de la variable dans la fonction sinusoidale de la f.b.
                                               ! itere sur les f.b., les traite une par une pour boxAB (d0d1d2d3box n'evalue que la valeur d'UNE f.b. (et derivees) sur UN point de grille
        base%tab_ndim_index(1,ib) = ib
        IF (debug) write(out_unit,*) 'basis, particle in a box[0,Pi]:',ib
        DO k=1,nqo                             ! k, l'indice du point de grille qur lequel evalue ib_ieme f.b. et derivees 
          CALL d0d1d2d3box(base%x(1,k),d0,d1,d2,d3,ib)
          base%dnRGB%d0(k,ib)     = d0
          base%dnRGB%d1(k,ib,1)   = d1
          base%dnRGB%d2(k,ib,1,1) = d2
WRITE(*,*) "SHAPE", SHAPE(base%dnRGB%d0)
WRITE(*,*) "SIZES", SIZE(base%dnRGB%d0, dim=1), SIZE(base%dnRGB%d0, dim=2)
WRITE(*,*) "ib, b%nb, k, nqo", ib, base%nb, k, nqo 
STOP
         !write(out_unit,*) ib,k,d0,d1,d2
        END DO
    END DO
!      CALL d0d1d2poly_Hermite_exp_grille(                                       &
!                             base%x(1,:),                                       &
!                             base%dnRGB%d0(:,:),                                &
!                             base%dnRGB%d1(:,:,1),                              &
!                             base%dnRGB%d2(:,:,1,1),                            &
!                             base%nb,nqo,deriv,num,step)
      !CALL Weight_OF_grid_basis(base)
      WRITE(*,*) "nqo_save, nqo", nqo_save, nqo
      CALL Weight_OF_grid(base%w, base%dnRGB%d0, nqo_save, nqo)
      !CALL dealloc_dnb_OF_basis(base)
      base%wrho(:) = base%w(:) * base%rho(:)   ! base%rho(:) = ONE 

    ELSE                                       ! pas besoin de recalculer les poids associes aux basis%x puisque on prend la meme grille que celle de Gauss a nq_max_Nested gp
      CALL alloc_dnb_OF_basis(base)            ! Procedure generique : il y a la meme au meme endroit dans sub_quadra_box, pas a changer
      DO ib=1,base%nb                          ! ib le numero de la fonction de base ergo le coefficient de la variable dans la fonction sinusoidale de la f.b.
                                               ! itere sur les f.b., les traite une par une pour boxAB (d0d1d2d3box n'evalue que la valeur d'UNE f.b. (et derivees) sur UN point de grille
        base%tab_ndim_index(1,ib) = ib
        IF (debug) write(out_unit,*) 'basis, particle in a box[0,Pi]:',ib
        DO k=1,nqo                             ! k, l'indice du point de grille qur lequel evalue ib_ieme f.b. et derivees 
          CALL d0d1d2d3box(base%x(1,k),d0,d1,d2,d3,ib)
          base%dnRGB%d0(k,ib)     = d0
          base%dnRGB%d1(k,ib,1)   = d1
          base%dnRGB%d2(k,ib,1,1) = d2
WRITE(*,*) "SHAPE", SHAPE(base%dnRGB%d0)
WRITE(*,*) "SIZES", SIZE(base%dnRGB%d0, dim=1), SIZE(base%dnRGB%d0, dim=2)
WRITE(*,*) "ib, b%nb, k, nqo", ib, base%nb, k, nqo 
        END DO
      END DO
      base%w(:)    = w_loc(nq1:nq2)
      base%wrho(:) = base%w(:) * base%rho(:)   ! base%rho(:) = ONE 
WRITE(*,*) "SHAPE", SHAPE(base%wrho), SHAPE(base%w), SHAPE(base%w)
WRITE(*,*) "Poireaux", SIZE(base%wrho),  SIZE(base%w), SIZE(base%w)
    END IF

WRITE(*,*) "positions", base%x
WRITE(*,*) "poids", base%w
FLUSH(6)

    IF (base%nb == nq) THEN
        base%dnRGB%d0(:,nq) = base%dnRGB%d0(:,nq) / sqrt(TWO)
        base%dnRGB%d1(:,nq,:) = base%dnRGB%d1(:,nq,:) / sqrt(TWO)
        base%dnRGB%d2(:,nq,:,:) = base%dnRGB%d2(:,nq,:,:) / sqrt(TWO)
    END IF

    base%nb = nb                               ! recover nb ! qui n'a pas change entre temps : peut-etre supprimer
    IF (debug) THEN
      write(out_unit,*) 'new w',base%w
      CALL RecWrite_basis(base,write_all=.TRUE.)
    END IF

    IF (Debug_math) THEN
      WRITE(99,*) "--- The constructed grid points"
      WRITE(99,*) "base%x(1,:): Size = ", SIZE(base%x(1,:))
      DO k=1, SIZE(base%x(1,:))
        WRITE(99,*) base%x(1,k)
      END DO
      FLUSH(99)
      WRITE(99,*) "base%w(:): Size = ", SIZE(base%w(:))
      DO k=1, SIZE(base%w(:))
        WRITE(99,*) base%w(k)
      END DO
      FLUSH(99)
    END IF

    ! calcul des valeurs des polynomes de hermites et des derivees en chaque
    ! point de la quadrature. ! already done above !!! 
!----------------------------------------------------------
! Only for the sym/nosym distinction that were useful in the Nested/Hermite polynomial situation, that is not for our Nested/boxAB one.
!    deriv = .TRUE.
!    CALL alloc_dnb_OF_basis(base)
!
!    IF (paire == 0) THEN
!      IF (base%print_info_OF_basisDP) write(out_unit,*) '      even Hermite polynomials'
!      base%tab_ndim_index(1,:) = [(2*i-1,i=1,base%nb)]
!      CALL d0d1d2poly_Hermite_0_exp_grille(                                   &
!                           base%x(1,:),                                       &
!                           base%dnRGB%d0(:,:),                                &
!                           base%dnRGB%d1(:,:,1),                              &
!                           base%dnRGB%d2(:,:,1,1),                            &
!                           base%nb,nqo,deriv,num,step)
!    ELSE IF (paire == 1) THEN
!      IF (base%print_info_OF_basisDP) write(out_unit,*) '      odd Hermite polynomials'
!      base%tab_ndim_index(1,:) = [(2*i,i=1,base%nb)]
!      CALL d0d1d2poly_Hermite_1_exp_grille(                                   &
!                           base%x(1,:),                                       &
!                           base%dnRGB%d0(:,:),                                &
!                           base%dnRGB%d1(:,:,1),                              &
!                           base%dnRGB%d2(:,:,1,1),                            &
!                           base%nb,nqo,deriv,num,step)
!    ELSE
!      IF (base%print_info_OF_basisDP) write(out_unit,*) '      All Hermite polynomials'
!      base%tab_ndim_index(1,:) = [(i,i=1,base%nb)]
!      CALL d0d1d2poly_Hermite_exp_grille(                                     &
!                           base%x(1,:),                                       &
!                           base%dnRGB%d0(:,:),                                &
!                           base%dnRGB%d1(:,:,1),                              &
!                           base%dnRGB%d2(:,:,1,1),                            &
!                           base%nb,nqo,deriv,num,step)
!    END IF
!----------------------------------------------------------

    CALL dealloc_NParray(x_loc,"x_loc",name_sub)
    CALL dealloc_NParray(w_loc,"w_loc",name_sub)

   !-----------------------------------------------------------
    IF (debug) THEN
      CALL RecWrite_basis(base)
      write(out_unit,*) 'END ',name_sub
      flush(out_unit)
    END IF
   !-----------------------------------------------------------
  END SUBROUTINE sub_quadra_boxabNested2_old

