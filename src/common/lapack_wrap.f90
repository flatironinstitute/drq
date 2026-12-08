!
!  This file contains drq_dinverse, the inverse of a real matrix by the
!  LAPACK routines dgetrf and dgetri: the part of fmm3dbie's
!  src/common/lapack_wrap.f90 used here, with the code unchanged except
!  for the prefix drq_ of its name, so that the library can be linked
!  with fmm3dbie.
!
subroutine drq_dinverse(n, a, info, ainv)
  implicit double precision (a-h,o-z)
  integer *8 n, info
  double precision :: a(n,n), ainv(n,n)

  integer nuse, incx, incy, infouse  
  double precision, allocatable :: work(:)
  integer, allocatable :: ipiv(:)

  !
  ! call the LAPACK routine to compute the inverse of the matrix a
  !
  ! Input:
  !   n - dimension of a
  !   a - matrix to invert, it is not harmed
  !
  ! Output:
  !   info - lapack info
  !   ainv - the inverse of a, computed using Gaussian elimination
  !
  !

  nuse = n
  incx = 1
  incy = 1
  call dcopy(nuse*nuse, a, incx, ainv, incy)
  allocate(ipiv(nuse))
  call dgetrf(nuse, nuse, ainv, nuse, ipiv, infouse)

  lwork = 10*nuse
  allocate(work(lwork))
  call dgetri(nuse, ainv, nuse, ipiv, work, lwork, infouse)

  info = infouse

  return
end subroutine drq_dinverse

