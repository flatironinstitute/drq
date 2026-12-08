!
!  This file contains the Koornwinder polynomials on the reference
!  triangle and the Vioreanu-Rokhlin nodes and weights of fmm3dbie:
!  the part of fmm3dbie's src/tria_routs/koornexps.f90 used here, with
!  the code unchanged except that the routines are renamed with the
!  prefix drq_ (get_vioreanu_* becomes drq_vr_*), so that the library
!  can be linked with fmm3dbie, and that errors are printed with print
!  instead of prinf.  The nodes and weights are read from the data
!  files koorn-uvs-dat.txt and koorn-wts-dat.txt of fmm3dbie.
!
!
! Orthgonal polynomials on the simplex (Koornwinder pols)
! (c) 2017 Mike O'Neil
! Contact: oneil@cims.nyu.edu
!
! These codes are similar in nature to those in ortho2eva.f and
! ortho2exps.f, however they *only* compute polynomials on the
! simplex, and not the "standard" equilateral triangle or
! Koornwinders original triangle, 0<u<v<1.
!
! Furthermore, consolidated version of Vioreanu-Rokhlin quadrature
! nodes and weight calculations are contained.
!
!
! Relevant routines for the average user:
!
!   drq_koorn_pols - return a bunch of values of orthonormal pols on the
!       simplex
!
!   drq_koorn_ders - return a bunch of values of orthonormal pols, along
!       with their first derivatives on the simplex
!
!   drq_koorn_vals2coefs - construct the matrix mapping values to
!       coefficients in an orthogonal pol expansion (works for
!       arbitrary point distributions)
!
!   drq_koorn_coefs2vals - construct the matrix mapping coefficients to
!       values in an orthogonal pol expansion on the simplex
!
!   drq_koornf_init - initialization routine for faster evaluation of
!     polynomials and ders
!
!   drq_koornf_pols - faster koornwinder polynomial evaluation routine
!      after precomputed coeffcients
!
! Library dependencies:
!   LAPACK
!   lapack_wrap.f90
!
!

subroutine drq_vr_wts(norder,npols,wts)
!
!f2py intent(in) norder,npols
!f2py intent(out) wts
!
!  This subroutine extracts the precomputed vioreanu quadrature weights
!  
!  Input arguments
!    
!    - norder: integer *8
!        input order. Must be between 0 and 20
!    - npols: integer *8
!        npols = (norder+1)*(norder+2)/2
!
!  Output arguments
!
!    - wts: double precision(npols)
!        vioreanu quadrature weights of order=norder+1
!
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  integer *8, intent(in) :: norder,npols
  real *8, intent(out) :: wts(npols)

  INCLUDE 'koorn-wts-dat.txt'
  
end subroutine drq_vr_wts






subroutine drq_vr_nodes(norder,npols,uvs)
!
!f2py intent(in) norder,npols
!f2py intent(out) uvs
!
!  This subroutine extracts the precomputed vioreanu quadrature
!  or discretization nodes
!  
!  Input arguments
!    
!    - norder: integer *8
!        input order. Must be between 0 and 20
!    - npols: integer *8
!        npols = (norder+1)*(norder+2)/2
!
!  Output arguments
!
!    - uvs: double precision(2,npols)
!        vioreanu quadrature nodes of order=norder+1
!
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  integer *8, intent(in) :: norder,npols
  real *8, intent(out) :: uvs(2,npols)

  INCLUDE 'koorn-uvs-dat.txt'
  
end subroutine drq_vr_nodes






subroutine drq_vr_nodes_wts(norder,npols,uvs,wts)
!
!f2py intent(in) norder,npols
!f2py intent(out) uvs,wts
!
!  This subroutine extracts the precomputed vioreanu quadrature
!  or discretization nodes and the corresponding weights
!  
!  Input arguments
!    
!    - norder: integer *8
!        input order. Must be between 0 and 20
!    - npols: integer *8
!        npols = (norder+1)*(norder+2)/2
!
!  Output arguments
!
!    - uvs: double precision(2,npols)
!        vioreanu quadrature nodes of order=norder+1
!    - wts: double precision(npols)
!        vioreanu quadrature weights of order=norder+1
!
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  integer *8, intent(in) :: norder,npols
  real *8, intent(out) :: uvs(2,npols),wts(npols)

  call drq_vr_nodes(norder,npols,uvs)
  call drq_vr_wts(norder,npols,wts)
  
end subroutine drq_vr_nodes_wts




subroutine drq_koorn_pols(uv, nmax, npols, pols)
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  real *8 :: uv(2), pols(*)

  real *8 :: legpols(0:100), jacpols(0:100,0:100)

  !
  ! This subroutine evalutes a bunch of orthogonal polynomials on the
  ! simplex with vertices (0,0), (1,0), (0,1). The polynomials
  ! computed by this routine are normalized and rotated Koornwinder
  ! polynomials, which are classically defined on the triangle with
  ! vertices (0,0), (1,0), (1,1), and given analytically as:
  !
  !   K_{n,k}(x,y) = P_{n-k}^(0,2k+1) (2x-1)  x^k  P_k(2y/x-1)
  !
  ! After mapping to the uv-simplex via the change of variables
  !
  !      u = y,  v = 1-x
  !
  ! these polynomials are given as
  !
  !   K_{n,k}(u,v) = P_{n-k}^(0,2k+1) (1-2v)  (1-v)^k  \cdot
  !        P_k((2u+v-1)/(1-v))
  !
  ! See Koornwinder 1975 for details, or the NIST handbook.
  !
  ! Input:
  !   uv - a point in the simplex (0,0), (1,0), (0,1)
  !   nmax - maximum degree polynomials to compute, a total of
  !       (nmax+1)(nmax+2)/2 values are returned
  !
  ! Output:
  !   npols - number of pols = (nmax+1)*(nmax+2)/2
  !   pols - values of all the polynomials, ordered in the following
  !       (n,k) manner:
  !
  !            (0,0), (1,0), (1,1), (2,0), (2,1), (2,2), etc.
  !
  !
  done = 1
  if (nmax .ge. 100) then
    !!!!print *, 'nmax too large, nmax = ', nmax
    print *, "nmax too large, nmae = ", nmax
    stop
  end if
  

  !
  ! first run the recurrence for P_k(z/y)*y^k
  !
  u = uv(1)
  v = uv(2)
  z = 2*u+v-1
  y = 1-v

  legpols(0) = 1
  legpols(1) = z

  do k=1,nmax
    legpols(k+1) = ((2*k+1)*z*legpols(k) - k*legpols(k-1)*y*y)/(k+1)
  end do

  !!call prin2('legpols = *', legpols, nmax+1)
  !!stop
  

  !
  ! now loop over degrees, in reverse order,
  ! and for each run the jacobi recurrence
  !
  x = 1-2*v
  
  do k = 0,nmax
    beta = 2*k+1    
    jacpols(0,k) = 1
    jacpols(1,k) = (-beta + (2+beta)*x)/2
    
    do n = 1,nmax-k-1
      an = (2*n+beta+1)*(2*n+beta+2)/2/(n+1)/(n+beta+1)
      bn = (-beta**2)*(2*n+beta+1)/2/(n+1)/(n+beta+1)/(2*n+beta)
      cn = n*(n+beta)*(2*n+beta+2)/(n+1)/(n+beta+1)/(2*n+beta)
      jacpols(n+1,k) = (an*x + bn)*jacpols(n,k) - cn*jacpols(n-1,k)
    end do

  end do


  !do k = 0,nmax
  !  call prinf('k = *', k, 1)
  !  call prin2('jacpols = *', jacpols(0,k), nmax-k+1)
  !end do

  !
  ! now assemble the ORTHONORMAL koornwinder polynomials
  !
  iii = 0
  do n = 0,nmax
    do k = 0,n
      sc = sqrt(done/(2*k+1)/(2*n+2))
      iii = iii + 1
      pols(iii) = legpols(k)*jacpols(n-k,k)/sc
    end do
  end do

  npols = iii
  
  return
end subroutine drq_koorn_pols





subroutine drq_koorn_ders(uv, nmax, npols, pols, ders)
!-----------------------
!  This subroutine evaluates the koornwinder polynomials and its
!  derivatives upto a total order nmax
!
!  Input arguments:
!
!    - uv: double precision (2)
!        uv coordinates on $T_{0}$ where polynomials and derivatives
!        are to be evaluated
!
!    - nmax: integer *8
!        total order upto which polynomials and derivatives are to
!        be evaluated
!
!    - npols: integer *8
!        total number of polynomials = (norder+1)*(norder+2)/2
!
!  Output parameters:
!   
!    - pols: double precision(npols)
!        Koornwinder polynomials at uv
!
!    - ders: double precision(2,npols)
!        Derivative of koornwinder polynomails at uv
!---------------------
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  integer *8, intent(in) :: nmax,npols
  real *8, intent(in) :: uv(2)
  real *8, intent(out) :: pols(npols), ders(2,npols)

  real *8 :: legpols(0:100), jacpols(0:100,0:100)
  real *8 :: legu(0:100), legv(0:100)
  real *8 :: jacv(0:100,0:100)
  
  
  !
  ! This subroutine evalutes a bunch of orthogonal polynomials (and
  ! their first partial derivatives) on the simplex with
  ! vertices (0,0), (1,0), (0,1). The polynomials computed by this
  ! routine are normalized and rotated Koornwinder polynomials, which
  ! are classically defined on the triangle with vertices (0,0),
  ! (1,0), (1,1), and given analytically as:
  !
  !   K_{n,k}(x,y) = P_{n-k}^(0,2k+1) (2x-1)  x^k  P_k(2y/x-1)
  !
  ! After mapping to the uv-simplex via the change of variables
  !
  !      u = y,  v = 1-x
  !
  ! these polynomials are given as
  !
  !   K_{n,k}(u,v) = P_{n-k}^(0,2k+1) (1-2v)  (1-v)^k  \cdot
  !        P_k((2u+v-1)/(1-v))
  !
  ! See Koornwinder 1975 for details, or the NIST handbook.
  !
  ! Input:
  !   uv - a point in the simplex (0,0), (1,0), (0,1)
  !   nmax - maximum degree polynomials to compute, a total of
  !       (nmax+1)(nmax+2)/2 values are returned
  !
  ! Output:
  !   pols - values of all the polynomials, ordered in the following
  !       (n,k) manner:
  !
  !            (0,0), (1,0), (0,1), (2,0), (1,1), (0,2), etc.
  !
  !   ders - partial derivatives with respect to u and v
  !
  !


  done = 1
  if (nmax .ge. 100) then
    print *, 'nmax too large, nmax = ', nmax
    stop
  end if
  

  !
  ! first run the recurrence for P_k(z/y)*y^k
  !
  u = uv(1)
  v = uv(2)
  z = 2*u+v-1
  y = 1-v

  legpols(0) = 1
  legpols(1) = z

  legu(0) = 0
  legu(1) = 2

  legv(0) = 0
  legv(1) = 1

  do k=1,nmax
    legpols(k+1) = ((2*k+1)*z*legpols(k) - k*legpols(k-1)*y*y)/(k+1)
    legu(k+1) = ((2*k+1)*(2*legpols(k) + z*legu(k)) - &
        k*legu(k-1)*y*y)/(k+1)
    legv(k+1) = ((2*k+1)*(legpols(k) + z*legv(k)) - &
        k*(legv(k-1)*y*y - 2*legpols(k-1)*y ))/(k+1)
  end do


  !
  ! now loop over degrees, in reverse order,
  ! and for each run the jacobi recurrence
  !
  x = 1-2*v
  
  do k = 0,nmax
    beta = 2*k+1    
    jacpols(0,k) = 1
    jacpols(1,k) = (-beta + (2+beta)*x)/2

    jacv(0,k) = 0
    jacv(1,k) = -(2+beta)

    do n = 1,nmax-k-1
      an = (2*n+beta+1)*(2*n+beta+2)/2/(n+1)/(n+beta+1)
      bn = (-beta**2)*(2*n+beta+1)/2/(n+1)/(n+beta+1)/(2*n+beta)
      cn = n*(n+beta)*(2*n+beta+2)/(n+1)/(n+beta+1)/(2*n+beta)
      jacpols(n+1,k) = (an*x + bn)*jacpols(n,k) - cn*jacpols(n-1,k)
      jacv(n+1,k) = -2*an*jacpols(n,k) + (an*x + bn)*jacv(n,k) &
          - cn*jacv(n-1,k)
    end do

  end do


  !
  ! now assemble the ORTHONORMAL koornwinder polynomials
  !
  iii = 0
  do n = 0,nmax
    do k = 0,n
      sc = sqrt(done/(2*k+1)/(2*n+2)) 
      iii = iii + 1
      pols(iii) = legpols(k)*jacpols(n-k,k)/sc 
      ders(1,iii) = legu(k)*jacpols(n-k,k)/sc 
      ders(2,iii) = (legv(k)*jacpols(n-k,k) + &
           legpols(k)*jacv(n-k,k))/sc 
    end do
  end do


  return
end subroutine drq_koorn_ders





subroutine drq_koorn_vals2coefs(nmax, npols, uvs, amat)
!
!f2py intent(in) nmax,npols,uvs
!f2py intent(out) amat
!
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  integer *8, intent(in) :: nmax,npols
  real *8, intent(in) :: uvs(2,npols)
  real *8, intent(out) :: amat(npols,npols)

  real *8, allocatable :: bmat(:,:)
  
  !
  ! This routine returns a square matrix that maps point values of a
  ! function to coefficients in an orthonormal polynomial expansion on
  ! the simplex (0,0), (1,0), (0,1). The point locations can be
  ! arbitrary, but note that they WILL affect the conditioning of this
  ! matrix.
  !
  ! Input:
  !   nmax, npols - order of expansion, it should be the case that
  !       npols = (nmax+1)(nmax+2)/2
  !   uvs - point locations, npols of them
  !
  ! Output:
  !   amat - matrix such that coefs = amat*vals
  !
  !

  done = 1

  allocate(bmat(npols,npols))
  call drq_koorn_coefs2vals(nmax, npols, uvs, bmat)
  
  !
  ! now construct its inverse
  !
  call drq_dinverse(npols, bmat, info, amat)
  
  return
end subroutine drq_koorn_vals2coefs





subroutine drq_koorn_coefs2vals(nmax, npols, uvs, amat)
!
!f2py intent(in) nmax,npols,uvs
!f2py intent(out) amat
!
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  integer *8, intent(in) :: nmax,npols
  real *8, intent(in) :: uvs(2,npols)
  real *8, intent(out) :: amat(npols,npols)

  real *8 :: pols(2000)
  
  !
  ! This routine returns a square matrix that maps coefficients in an
  ! orthonormal polynomial expansion on the simplex (0,0), (1,0),
  ! (0,1) to function values at the points uvs. The point locations
  ! can be arbitrary, but note that they WILL affect the conditioning
  ! of this matrix.
  !
  ! Input:
  !   nmax, npols - order of expansion, it should be the case that
  !       npols = (nmax+1)(nmax+2)/2
  !   uvs - point locations, npols of them
  !
  ! Output:
  !   amat - matrix such that vals = amat*coefs
  !
  !

  done = 1

  do i = 1,npols
    call drq_koorn_pols(uvs(1,i), nmax, npols2, pols)
    do j = 1,npols
      amat(i,j) = pols(j)
    end do
  end do
 
  return
end subroutine drq_koorn_coefs2vals




























  


!
! faster version for real argument 
!


subroutine drq_koornf_init(nmax, rat1, rat2, rsc1)
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
!
! Precompute the recurrence coefficients for the fast
! evaluation of koornwinder functions on triangles and their derivatives
!    
! Parameters:
!   nmax                      must be non-negative
!   rat1(1:2,0:nmax)          recurrence coefficients
!   rat2(1:3,0:nmax,0:nmax)   recurrence coefficients
!   rsc1(0:nmax,0:nmax)       scaling factors
!
  real *8 :: rat1(2,0:nmax)
  real *8 :: rat2(3,0:nmax,0:nmax)
  real *8 :: rsc1(0:nmax,0:nmax)

  do k=0,nmax
    do l=0,nmax
      rsc1(l,k) = 0
      rat2(1,l,k) = 0
      rat2(2,l,k) = 0
      rat2(3,l,k) = 0
    enddo
    rat1(1,k) = 0
    rat1(2,k) = 0
  enddo

  do k=1,nmax
     rat1(1,k) = (2*k+1)/(k+1.0d0)
     rat1(2,k) = -k/(k+1.0d0)
  enddo
  
  do k = 0,nmax
     beta = 2*k+1

     if(nmax.gt.0) then
       rat2(1,1,k) = (2+beta)/2
       rat2(2,1,k) = -beta/2
     endif

     do n = 1,nmax-k-1
        an = (2*n+beta+1)*(2*n+beta+2)/2/(n+1.0d0)/(n+beta+1)
        bn = (-beta**2)*(2*n+beta+1)/2/(n+1.0d0)/(n+beta+1)/(2*n+beta)
        cn = n*(n+beta)*(2*n+beta+2)/(n+1.0d0)/(n+beta+1)/(2*n+beta)
        rat2(1,n+1,k) = an
        rat2(2,n+1,k) = bn
        rat2(3,n+1,k) = -cn
     enddo
  enddo

  done=1
  !
  ! now assemble the ORTHONORMAL koornwinder polynomials
  !
  iii = 0
  do n = 0,nmax
    do k = 0,n
      sc = sqrt(done/(2*k+1)/(2*n+2))
      iii = iii + 1
      rsc1(n-k,k) = 1/sc
    end do
  end do
  
  return
end subroutine drq_koornf_init



subroutine drq_koornf_pols(uv, nmax, npols, pols, rat1, rat2, rsc1)
  implicit real *8 (a-h,o-z)
  implicit integer *8 (i-n)
  real *8 :: uv(2), pols(*)

  real *8 :: rat1(2,0:nmax)
  real *8 :: rat2(3,0:nmax,0:nmax)
  real *8 :: rsc1(0:nmax,0:nmax)
  real *8 :: legpols(0:100), jacpols(0:100,0:100)

  !
  ! This subroutine evalutes a bunch of orthogonal polynomials on the
  ! simplex with vertices (0,0), (1,0), (0,1). The polynomials
  ! computed by this routine are normalized and rotated Koornwinder
  ! polynomials, which are classically defined on the triangle with
  ! vertices (0,0), (1,0), (1,1), and given analytically as:
  !
  !   K_{n,k}(x,y) = P_{n-k}^(0,2k+1) (2x-1)  x^k  P_k(2y/x-1)
  !
  ! After mapping to the uv-simplex via the change of variables
  !
  !      u = y,  v = 1-x
  !
  ! these polynomials are given as
  !
  !   K_{n,k}(u,v) = P_{n-k}^(0,2k+1) (1-2v)  (1-v)^k  \cdot
  !        P_k((2u+v-1)/(1-v))
  !
  ! See Koornwinder 1975 for details, or the NIST handbook.
  !
  ! Input:
  !   uv - a point in the simplex (0,0), (1,0), (0,1)
  !   nmax - maximum degree polynomials to compute, a total of
  !       (nmax+1)(nmax+2)/2 values are returned
  !
  ! Output:
  !   npols - number of pols = (nmax+1)*(nmax+2)/2
  !   pols - values of all the polynomials, ordered in the following
  !       (n,k) manner:
  !
  !            (0,0), (1,0), (0,1), (2,0), (1,1), (0,2), etc.
  !
  !
  done = 1
  if (nmax .ge. 100) then
     print *, 'nmax too large, nmax = ', nmax
     stop
  end if

  u = uv(1)
  v = uv(2)

  !
  ! first run the recurrence for P_k(z/y)*y^k
  !
  z = 2*u+v-1
  y = 1-v

  legpols(0) = 1
  legpols(1) = z

  do k=1,nmax-1
     legpols(k+1) = rat1(1,k)*z*legpols(k) + rat1(2,k)*legpols(k-1)*y*y
  end do

  !!call prin2('legpols = *', legpols, nmax+1)
  !!stop
  

  !
  ! now loop over degrees, in reverse order,
  ! and for each run the jacobi recurrence
  !
  x = 1-2*v
  
  do k = 0,nmax
     jacpols(0,k) = 1
     if(nmax.gt.0) jacpols(1,k) = rat2(1,1,k)*x + rat2(2,1,k)

     do n = 1,nmax-k-1
        jacpols(n+1,k) = (rat2(1,n+1,k)*x + rat2(2,n+1,k))*jacpols(n,k) + &
             rat2(3,n+1,k)*jacpols(n-1,k)
     end do

  end do


  !do k = 0,nmax
  !  call prinf('k = *', k, 1)
  !  call prin2('jacpols = *', jacpols(0,k), nmax-k+1)
  !end do

  !
  ! now assemble the ORTHONORMAL koornwinder polynomials
  ! compatible with drq_koorn_pols
  !
  iii = 0
  do n = 0,nmax
    do k = 0,n
      iii = iii + 1
      pols(iii) = legpols(k)*jacpols(n-k,k) * rsc1(n-k,k)
    end do
  end do

  npols = iii

  return
end subroutine drq_koornf_pols
