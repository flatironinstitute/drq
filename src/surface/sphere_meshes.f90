!
!  This file contains the module sphere_meshes, which allocates and
!  builds meshes of the unit sphere for the tests: the mesh of
!  drq_sphere, and an adaptive mesh with patches of the levels 0, 1
!  and 2.
!
!  User-callable routines:
!    - drq_unit_sphere: mesh of the unit sphere and its mean patch
!        diameter
!    - drq_sphere_adap: mesh of the unit sphere with patches of the
!        levels 0, 1 and 2 in bands of z
!
module sphere_meshes
  implicit none
  private
  public :: drq_unit_sphere
  public :: drq_sphere_adap

contains

  subroutine drq_sphere_adap(norder, na, band, npatches, npts, &
       norders, ixyzs, iptype, srcvals, ilevs, h, ier)
!
!  Allocate and build a mesh of the unit sphere with patches of the
!  levels 0, 1 and 2.  The patches of the mesh of drq_unit_sphere
!  whose centers have z > -band are divided into four, and the
!  children whose centers have z > band once more.  A patch of level
!  l >= 1 is the image of a triangle in the parameter plane of its
!  patch of level 0 under the interpolant of that patch, projected
!  radially onto the sphere; its center is the image of the centroid
!  of the triangle.  The nodes are the images of the Vioreanu-Rokhlin
!  nodes, and the normals are the nodes themselves.  The quadrature
!  weights are not computed.
!
!  Input arguments:
!    - norder: integer(8)
!        order of the patches
!    - na: integer(8)
!        number of squares along each edge of the cube for the
!        patches of level 0 (drq_sphere)
!    - band: real(8)
!        patches with centers at z > -band are divided once, and
!        those at z > band twice
!
!  Output arguments:
!    - npatches: integer(8)
!        number of patches
!    - npts: integer(8)
!        number of nodes, npatches*(norder+1)*(norder+2)/2
!    - norders: integer(8), allocatable (npatches)
!        order of each patch, norder
!    - ixyzs: integer(8), allocatable (npatches+1)
!        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
!    - iptype: integer(8), allocatable (npatches)
!        patch type, 1 (triangle with Vioreanu-Rokhlin nodes)
!    - srcvals: real(8), allocatable (12,npts)
!        node, dx/du, dx/dv and unit normal at each node
!    - ilevs: integer(8), allocatable (npatches)
!        level of each patch, 0, 1 or 2
!    - h: real(8)
!        mean patch diameter of the patches of level 0
!    - ier: integer(8)
!        error code: 0 on success; other values are passed on from
!        drq_unit_sphere
!
    implicit none
    integer(8), intent(in) :: norder, na
    real(8), intent(in) :: band
    integer(8), intent(out) :: npatches, npts, ier
    integer(8), allocatable, intent(out) :: norders(:)
    integer(8), allocatable, intent(out) :: ixyzs(:), iptype(:)
    integer(8), allocatable, intent(out) :: ilevs(:)
    real(8), allocatable, intent(out) :: srcvals(:,:)
    real(8), intent(out) :: h
    integer(8) :: npatches0, npts0, npols, leaf, nleaf, pass
    integer(8) :: nleaf0, k, l, node
    integer(8), allocatable :: norders0(:), ixyzs0(:), iptype0(:)
    integer(8), allocatable :: parent(:), level(:)
    real(8), allocatable :: srcvals0(:,:), qwts0(:)
    real(8), allocatable :: coefs(:,:,:), triangle(:,:,:), uvs(:,:)
    real(8), allocatable :: umat(:,:), pols(:), ders(:,:)
    real(8) :: mid(2,3), edge(2,2), uv(2), x(3), dx(3,2), y(3), dy(3,2)
    real(8) :: radius

    call drq_unit_sphere(norder, na, npatches0, npts0, norders0, &
         ixyzs0, iptype0, srcvals0, qwts0, h, ier)
    if (ier /= 0_8) return
    npols = (norder+1_8)*(norder+2_8)/2_8
    allocate(uvs(2,npols), umat(npols,npols), pols(npols))
    allocate(ders(2,npols), coefs(npols,3,npatches0))
    call drq_vr_nodes(norder, npols, uvs)
    call drq_koorn_vals2coefs(norder, npols, uvs, umat)
    do leaf = 1_8, npatches0
       do k = 1_8, 3_8
          coefs(:,k,leaf) = matmul(umat, srcvals0(k, &
               ixyzs0(leaf):ixyzs0(leaf)+npols-1_8))
       enddo
    enddo

    ! leaves: the base patch, the triangle in its parameter plane, level
    allocate(parent(16_8*npatches0), level(16_8*npatches0))
    allocate(triangle(2,3,16_8*npatches0))
    nleaf = npatches0
    do leaf = 1_8, npatches0
       parent(leaf) = leaf
       level(leaf) = 0_8
       triangle(:,:,leaf) = reshape([0.0d0, 0.0d0, 1.0d0, 0.0d0, 0.0d0, &
            1.0d0], [2,3])
    enddo
    do pass = 1_8, 2_8
       nleaf0 = nleaf
       do leaf = 1_8, nleaf0
          if (level(leaf) /= pass-1_8) cycle
          uv = sum(triangle(:,:,leaf), 2)/3.0d0
          call leaf_point(leaf, uv, x, dx)
          if (x(3) <= (2.0d0*dble(pass)-3.0d0)*band) cycle
          mid(:,1) = (triangle(:,1,leaf) + triangle(:,2,leaf))/2.0d0
          mid(:,2) = (triangle(:,2,leaf) + triangle(:,3,leaf))/2.0d0
          mid(:,3) = (triangle(:,3,leaf) + triangle(:,1,leaf))/2.0d0
          do k = 1_8, 3_8
             parent(nleaf+k) = parent(leaf)
             level(nleaf+k) = pass
          enddo
          triangle(:,:,nleaf+1_8) = reshape([mid(:,1), &
               triangle(:,2,leaf), mid(:,2)], [2,3])
          triangle(:,:,nleaf+2_8) = reshape([mid(:,3), mid(:,2), &
               triangle(:,3,leaf)], [2,3])
          triangle(:,:,nleaf+3_8) = mid
          triangle(:,:,leaf) = reshape([triangle(:,1,leaf), mid(:,1), &
               mid(:,3)], [2,3])
          level(leaf) = pass
          nleaf = nleaf + 3_8
       enddo
    enddo

    npatches = nleaf
    npts = npatches*npols
    allocate(norders(npatches), ixyzs(npatches+1_8))
    allocate(iptype(npatches), ilevs(npatches))
    allocate(srcvals(12,npts))
    do leaf = 1_8, npatches
       norders(leaf) = norder
       iptype(leaf) = 1_8
       ixyzs(leaf) = (leaf-1_8)*npols + 1_8
       ilevs(leaf) = level(leaf)
       edge(:,1) = triangle(:,2,leaf) - triangle(:,1,leaf)
       edge(:,2) = triangle(:,3,leaf) - triangle(:,1,leaf)
       do l = 1_8, npols
          uv = triangle(:,1,leaf) + uvs(1,l)*edge(:,1) + uvs(2,l)*edge(:,2)
          call leaf_point(leaf, uv, x, dx)
          node = ixyzs(leaf) + l - 1_8
          srcvals(1:3,node) = x
          srcvals(4:6,node) = matmul(dx, edge(:,1))
          srcvals(7:9,node) = matmul(dx, edge(:,2))
          srcvals(10:12,node) = x
       enddo
    enddo
    ixyzs(npatches+1_8) = npts + 1_8

  contains

    subroutine leaf_point(lf, uv0, xp, dxp)
!
!  The point xp of the patch of level 0 of leaf lf at the parameters
!  uv0, projected radially onto the sphere, and its derivatives dxp.
!
      integer(8), intent(in) :: lf
      real(8), intent(in) :: uv0(2)
      real(8), intent(out) :: xp(3), dxp(3,2)
      integer(8) :: kk
      call drq_koorn_ders(uv0, norder, npols, pols, ders)
      do kk = 1_8, 3_8
         y(kk) = dot_product(coefs(:,kk,parent(lf)), pols)
         dy(kk,1) = dot_product(coefs(:,kk,parent(lf)), ders(1,:))
         dy(kk,2) = dot_product(coefs(:,kk,parent(lf)), ders(2,:))
      enddo
      radius = sqrt(sum(y**2))
      xp = y/radius
      do kk = 1_8, 2_8
         dxp(:,kk) = (dy(:,kk) - xp*dot_product(xp, dy(:,kk)))/radius
      enddo
    end subroutine leaf_point

  end subroutine drq_sphere_adap

  subroutine drq_unit_sphere(norder, na, npatches, npts, norders, &
       ixyzs, iptype, srcvals, qwts, h, ier)
!
!  Allocate and build the mesh of the unit sphere centered at the
!  origin of drq_sphere, with 12*na**2 patches of order norder, and
!  return its mean patch diameter h, twice the mean of the radii of
!  drq_centroid_rads.
!
!  Input arguments:
!    - norder: integer(8)
!        order of the patches
!    - na: integer(8)
!        number of squares along each edge of the cube (drq_sphere)
!
!  Output arguments:
!    - npatches: integer(8)
!        number of patches, 12*na**2
!    - npts: integer(8)
!        number of nodes, npatches*(norder+1)*(norder+2)/2
!    - norders: integer(8), allocatable (npatches)
!        order of each patch, norder
!    - ixyzs: integer(8), allocatable (npatches+1)
!        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
!    - iptype: integer(8), allocatable (npatches)
!        patch type, 1 (triangle with Vioreanu-Rokhlin nodes)
!    - srcvals: real(8), allocatable (12,npts)
!        node, dx/du, dx/dv and unit normal at each node
!    - qwts: real(8), allocatable (npts)
!        smooth quadrature weights
!    - h: real(8)
!        mean patch diameter
!    - ier: integer(8)
!        error code: 0 on success; other values are passed on from
!        drq_sphere and drq_patch_corners
!
    implicit none
    integer(8), intent(in) :: norder, na
    integer(8), intent(out) :: npatches, npts, ier
    integer(8), allocatable, intent(out) :: norders(:)
    integer(8), allocatable, intent(out) :: ixyzs(:), iptype(:)
    real(8), allocatable, intent(out) :: srcvals(:,:), qwts(:)
    real(8), intent(out) :: h
    real(8), allocatable :: corners(:,:,:), centers(:,:), radii(:)
    real(8) :: center(3)

    ier = 0_8
    center = 0.0d0
    call drq_sphere_mem(1.0d0, na, norder, &
         npatches, npts)

    allocate(norders(npatches), ixyzs(npatches+1_8))
    allocate(iptype(npatches), srcvals(12,npts))
    allocate(qwts(npts))
    call drq_sphere(1.0d0, na, center, &
         norder, npatches, npts, norders, &
         ixyzs, iptype, srcvals, qwts, &
         ier)
    if (ier /= 0_8) return

    allocate(corners(3,3,npatches), centers(3,npatches))
    allocate(radii(npatches))
    call drq_patch_corners(npatches, norders, &
         ixyzs, iptype, npts, srcvals, corners, &
         ier)
    if (ier /= 0_8) return
    call drq_centroid_rads(npatches, corners, centers, radii, &
         ier)
    if (ier /= 0_8) return
    h = 2.0d0*sum(radii)/dble(npatches)
  end subroutine drq_unit_sphere

end module sphere_meshes
