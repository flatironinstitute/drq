!
!  This file contains the module ex_geom: the test surfaces of the
!  numerical examples in the fmm3dbie format, with their point sources,
!  exterior tests and target boxes.  The surfaces are the unit sphere;
!  the warped torus, cushion, stellarator and four interlocking tori of
!  the RRQ study; the warped torus refined toward a point source near
!  the surface; and the adaptive mesh of the torus with pins (geometry
!  wobbly) read from a .go3 file.  The patches are triangles of order
!  p-1 (iptype = 1), discretized at the p(p+1)/2 Vioreanu-Rokhlin nodes
!  of node order p.
!
!  User-callable routines:
!    - geom_build: a test surface for the node order p and the mesh
!        parameter n
!    - geom_exterior: whether a point lies outside a test surface
!    - geom_sources: the point sources inside a test surface
!    - geom_box: the box of the target grid of a test surface
!    - geom_torus_adaptive: the adaptive mesh of the warped torus
!        refined toward a point source near the surface
!    - geom_go3: the 2:1 balanced adaptive mesh of an fmm3dbie .go3
!        file
!
!  Internal routines:
!    - iltori_frame: position of a point relative to one of the
!        interlocking tori
!    - sphere: the unit sphere (drq_sphere)
!    - stellarator: the stellarator (drq_stellarator)
!    - torus_patches: the warped torus or the interlocking tori
!    - torus_eval: a point of a torus and its derivatives
!    - place_torus: moves a point of one of the interlocking tori to
!        its place
!    - cushion: the cushion over the cubed sphere
!    - fill_normal: the tangents and the unit normal of a node
!
module ex_geom
  implicit none
  private
  public :: geom_build, geom_exterior, geom_sources, geom_box
  public :: geom_torus_adaptive, geom_go3

  real(8), parameter :: pi = 3.141592653589793d0
!  warped torus: major radius wa and minor radius wb + wc cos(wm s +
!  wn t), s the poloidal and t the toroidal angle
  real(8), parameter :: wa = 1.0d0, wb = 0.5d0, wc = 0.065d0
  real(8), parameter :: wm = 3.0d0, wn = 5.0d0
!  interlocking tori: major radius ta and minor radius tb; torus k is
!  shifted by (k-1)*tshift along x
  real(8), parameter :: ta = 3.0d0, tb = 0.5d0, tshift = 4.95d0
!  strengths of the four point sources of the RRQ study (rng(4) there)
  real(8), parameter :: qsrc(4) = [5.89423745d0, 3.33548841d0, &
       5.92870287d0, 4.35694436d0]

contains

  subroutine geom_build(name, p, n, npatches, norders, ixyzs, iptype, &
       npts, srcvals, srccoefs, icomp, ier)
!
!  This subroutine discretizes the test surface name with patches of
!  order p-1.  The mesh parameter n sets the number of patches:
!    sphere       the unit sphere: 12 n^2 patches (cubed sphere)
!    torus        the warped torus: 6n x 12n rectangles in the poloidal
!                 and toroidal angles, two triangles each
!    cushion      12 n^2 patches (cubed sphere)
!    stellarator  12n x 36n rectangles in the parameter plane, those
!                 whose mapped edge lengths differ by more than a factor
!                 of 1.65 bisected in the longer direction, two
!                 triangles each
!    iltori       four tori of 6n x 36n rectangles, two triangles each
!
!  Input arguments:
!    - name: character *(*)
!        the surface: sphere, torus, cushion, stellarator or iltori
!    - p: integer *8
!        node order (patch order p-1)
!    - n: integer *8
!        mesh parameter
!
!  Output arguments:
!    - npatches: integer *8
!        number of patches
!    - norders: integer *8 (:), allocatable
!        order p-1 of every patch
!    - ixyzs: integer *8 (:), allocatable
!        ixyzs(j) is the first node of patch j, and ixyzs(npatches+1)
!        = npts+1
!    - iptype: integer *8 (:), allocatable
!        type of every patch, 1 (triangle with Vioreanu-Rokhlin nodes)
!    - npts: integer *8
!        number of surface nodes
!    - srcvals: real *8 (:,:), allocatable
!        srcvals(1:12,i) is node i, dx/du, dx/dv and the unit outward
!        normal there
!    - srccoefs: real *8 (:,:), allocatable
!        srccoefs(1:9,i) are the Koornwinder coefficients of x, dx/du
!        and dx/dv
!    - icomp: integer *8 (:), allocatable
!        connected component of every patch: its torus for iltori, 1
!        otherwise
!    - ier: integer *8
!        error code: 0 on success, 1 for an unknown name; otherwise
!        that of drq_sphere, drq_stellarator or drq_srccoefs
!
    character(*), intent(in) :: name
    integer(8), intent(in) :: p, n
    integer(8), intent(out) :: npatches, npts, ier
    integer(8), allocatable, intent(out) :: norders(:), ixyzs(:), iptype(:)
    integer(8), allocatable, intent(out) :: icomp(:)
    real(8), allocatable, intent(out) :: srcvals(:,:), srccoefs(:,:)
    integer(8) :: norder, npols, nuv(2), nb, j

    ier = 0
    norder = p - 1
    npols = p*(p+1)/2
    select case (name)
    case ('sphere')
       call drq_sphere_mem(1.0d0, n, norder, npatches, npts)
    case ('torus')
       nuv = [6*n, 12*n]
       npatches = 2*nuv(1)*nuv(2)
    case ('cushion')
       npatches = 12*n*n
    case ('stellarator')
       nuv = [12*n, 36*n]
       call drq_stellarator_mem(nuv, norder, npatches, npts)
    case ('iltori')
       nuv = [6*n, 36*n]
       npatches = 8*nuv(1)*nuv(2)
    case default
       ier = 1
       return
    end select
    npts = npatches*npols
    allocate(norders(npatches), ixyzs(npatches+1), iptype(npatches))
    allocate(icomp(npatches), srcvals(12,npts), srccoefs(9,npts))
    icomp = 1
    select case (name)
    case ('sphere')
       call sphere(npatches, npts, norder, n, norders, ixyzs, iptype, &
            srcvals, ier)
    case ('torus')
       call torus_patches(nuv, norder, npatches, npts, 1_8, wa, wb, wc, &
            norders, ixyzs, iptype, srcvals)
    case ('cushion')
       call cushion(n, norder, npatches, npts, norders, ixyzs, iptype, &
            srcvals)
    case ('stellarator')
       call stellarator(nuv, norder, npatches, npts, norders, ixyzs, &
            iptype, srcvals, ier)
    case ('iltori')
       call torus_patches(nuv, norder, npatches, npts, 4_8, ta, tb, 0.0d0, &
            norders, ixyzs, iptype, srcvals)
       nb = npatches/4
       do j = 1, npatches
          icomp(j) = (j-1)/nb + 1
       enddo
    end select
    if (ier /= 0) return
    call drq_srccoefs(npatches, norders, ixyzs, iptype, &
         npts, srcvals, srccoefs, ier)
  end subroutine geom_build

  logical function geom_exterior(name, x, tol)
!
!  This function returns .true. if the point x lies outside the exact
!  surface name by more than the margin tol, which is added to the
!  radius for the sphere and the cushion and to the squared minor
!  radius for the tori.  It returns .false. for any other surface.
!
!  Input arguments:
!    - name: character *(*)
!        the surface: sphere, torus, cushion or iltori
!    - x: real *8 (3)
!        the point
!    - tol: real *8
!        the margin; with tol < 0, points just inside count as outside
!
    character(*), intent(in) :: name
    real(8), intent(in) :: x(3), tol
    real(8) :: phi, theta, d, f, r, t
    integer(8) :: k

    select case (name)
    case ('sphere')
       geom_exterior = sqrt(sum(x**2)) > 1 + tol
    case ('torus')
       phi = atan2(x(2), x(1))
       d = sqrt(x(1)**2 + x(2)**2) - wa
       theta = atan2(x(3), d)
       f = wb + wc*cos(wm*theta + wn*phi)
       geom_exterior = d**2 + x(3)**2 > f**2 + tol
    case ('cushion')
       t = atan2(x(3), sqrt(x(1)**2 + x(2)**2))
       phi = atan2(x(2), x(1))
       f = sqrt(0.8d0 + 0.5d0*(cos(2*phi)-1)*(cos(4*t)-1))
       geom_exterior = sqrt(sum(x**2)) > f + tol
    case ('iltori')
       geom_exterior = .true.
       do k = 1, 4
          call iltori_frame(k, x, d, r)
          if (d**2 + r**2 <= tb**2 + tol) geom_exterior = .false.
       enddo
    case default
       geom_exterior = .false.
    end select
  end function geom_exterior

  subroutine iltori_frame(k, x, d, r)
!
!  This subroutine returns the position of x relative to torus k of the
!  interlocking tori: d is the distance from the axis of the torus minus
!  its major radius, and r the height above its plane, so that x lies
!  inside the torus if d^2 + r^2 < tb^2.
!
    integer(8), intent(in) :: k
    real(8), intent(in) :: x(3)
    real(8), intent(out) :: d, r
    real(8) :: xs
    xs = x(1) - (k-1)*tshift
    if (mod(k,2_8) == 1) then
       d = sqrt(xs**2 + x(2)**2) - ta
       r = x(3)
    else
       d = sqrt(xs**2 + x(3)**2) - ta
       r = x(2)
    endif
  end subroutine iltori_frame

  subroutine geom_sources(name, ns, src, q)
!
!  This subroutine returns the point sources inside the surface name
!  whose field u is the exact potential of the Green's identity tests
!  and the Dirichlet data of the exterior problems: four sources with
!  the strengths of the RRQ study for the warped torus, the cushion and
!  the interlocking tori (one in each torus), and three unit sources
!  for the torus with pins (wobbly).  For any other surface, ns = 0.
!
!  Input arguments:
!    - name: character *(*)
!        the surface: torus, cushion, iltori or wobbly
!
!  Output arguments:
!    - ns: integer *8
!        number of sources, at most 4
!    - src: real *8 (3,4)
!        src(:,j) is the location of source j
!    - q: real *8 (4)
!        q(j) is the strength of source j
!
    character(*), intent(in) :: name
    integer(8), intent(out) :: ns
    real(8), intent(out) :: src(3,4), q(4)
    ns = 4
    q = qsrc
    select case (name)
    case ('torus')
       src(:,1) = [1.0d0, 0.0d0, -0.02d0]
       src(:,2) = [-1.0d0, 0.0d0, 0.02d0]
       src(:,3) = [0.0d0, 1.0d0, 0.03d0]
       src(:,4) = [0.0d0, -1.0d0, -0.03d0]
    case ('cushion')
!  the points (0, 0.25 cos(2 pi t_j), 0.25 sin(2 pi t_j)) of the RRQ
!  study (t_j from rng(2) there)
       src(:,1) = [0.0d0, -0.23005483d0, 0.09785079d0]
       src(:,2) = [0.0d0, 0.24669031d0, 0.04054495d0]
       src(:,3) = [0.0d0, -0.23792743d0, -0.07674985d0]
       src(:,4) = [0.0d0, -0.22963931d0, 0.09882201d0]
    case ('iltori')
       src(:,1) = [ta, tb/5, tb/4]
       src(:,2) = [tshift-ta, -tb/4, -tb/6]
       src(:,3) = [ta+2*tshift, tb/5, tb/4]
       src(:,4) = [3*tshift-ta, -tb/4, -tb/6]
    case ('wobbly')
!  unit sources in the body and on the axes of two pins (radius about
!  0.05, from z = 1 to 1.5 above and below the body)
       ns = 3
       q = 1
       src(:,1) = [-2.25d0, 0.0d0, 0.0d0]
       src(:,2) = [-2.2494d0, -0.0015d0, 1.3d0]
       src(:,3) = [1.8209d0, -1.3227d0, -1.3d0]
    case default
       ns = 0
    end select
  end subroutine geom_sources

  subroutine geom_box(name, lo, hi)
!
!  This subroutine returns the box [lo(1),hi(1)] x [lo(2),hi(2)] x
!  [lo(3),hi(3)] of the target grid of the surface name: the boxes of
!  the RRQ study for the warped torus (the box also contains the source
!  and the finest patches of geom_torus_adaptive), the cushion and the
!  interlocking tori, and [-1.5,1.5]^3 otherwise.
!
!  Input arguments:
!    - name: character *(*)
!        the surface
!
!  Output arguments:
!    - lo: real *8 (3)
!        lower corner of the box
!    - hi: real *8 (3)
!        upper corner of the box
!
    character(*), intent(in) :: name
    real(8), intent(out) :: lo(3), hi(3)
    select case (name)
    case ('torus')
       lo = [-0.5d0, -0.5d0, -1.25d0]
       hi = [2.0d0, 2.0d0, 1.25d0]
    case ('cushion')
       lo = [0.0d0, 0.0d0, -1.5d0]
       hi = [1.5d0, 1.5d0, 1.5d0]
    case ('iltori')
       lo = [-5.0d0, -6.0d0, -6.0d0]
       hi = [20.0d0, 6.0d0, 6.0d0]
    case default
       lo = -1.5d0
       hi = 1.5d0
    end select
  end subroutine geom_box

  subroutine sphere(npatches, npts, norder, n, norders, ixyzs, iptype, &
       srcvals, ier)
!
!  This subroutine discretizes the unit sphere with the 12 n^2 patches
!  of order norder of the cubed sphere (drq_sphere).
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches, 12 n^2
!    - npts: integer *8
!        number of nodes
!    - norder: integer *8
!        order of the patches
!    - n: integer *8
!        mesh parameter
!
!  Output arguments:
!    - norders: integer *8 (npatches)
!        order of every patch
!    - ixyzs: integer *8 (npatches+1)
!        first node of every patch
!    - iptype: integer *8 (npatches)
!        type of every patch
!    - srcvals: real *8 (12,npts)
!        nodes, tangents and unit normals
!    - ier: integer *8
!        error code of drq_sphere
!
    integer(8), intent(in) :: npatches, npts, norder, n
    integer(8), intent(out) :: norders(npatches), ixyzs(npatches+1)
    integer(8), intent(out) :: iptype(npatches), ier
    real(8), intent(out) :: srcvals(12,npts)
    real(8), allocatable :: qwts(:)
    real(8) :: c0(3)
    allocate(qwts(npts))
    c0 = 0
    call drq_sphere(1.0d0, n, c0, norder, npatches, npts, &
         norders, ixyzs, iptype, srcvals, qwts, ier)
  end subroutine sphere

  subroutine stellarator(nuv, norder, npatches, npts, norders, ixyzs, &
       iptype, srcvals, ier)
!
!  This subroutine discretizes the stellarator of the RRQ study with
!  patches of order norder on the nuv(1) x nuv(2) parameter rectangles
!  of drq_stellarator.
!
!  Input arguments:
!    - nuv: integer *8 (2)
!        number of rectangles in each parameter
!    - norder: integer *8
!        order of the patches
!    - npatches: integer *8
!        number of patches, from drq_stellarator_mem
!    - npts: integer *8
!        number of nodes
!
!  Output arguments:
!    - norders: integer *8 (npatches)
!        order of every patch
!    - ixyzs: integer *8 (npatches+1)
!        first node of every patch
!    - iptype: integer *8 (npatches)
!        type of every patch
!    - srcvals: real *8 (12,npts)
!        nodes, tangents and unit normals
!    - ier: integer *8
!        error code of drq_stellarator
!
    integer(8), intent(in) :: nuv(2), norder, npatches, npts
    integer(8), intent(out) :: norders(npatches), ixyzs(npatches+1)
    integer(8), intent(out) :: iptype(npatches), ier
    real(8), intent(out) :: srcvals(12,npts)
    real(8), allocatable :: qwts(:)
    allocate(qwts(npts))
    call drq_stellarator(nuv, norder, npatches, npts, norders, &
         ixyzs, iptype, srcvals, qwts, ier)
  end subroutine stellarator

  subroutine torus_patches(nuv, norder, npatches, npts, ntor, a, b, w, &
       norders, ixyzs, iptype, srcvals)
!
!  This subroutine discretizes ntor tori of major radius a and minor
!  radius b + w cos(wm s + wn t), with s the poloidal and t the toroidal
!  angle.  Each torus has the 2 nuv(1) nuv(2) triangles of
!  drq_startorus_skel in the parameter plane (s,t), shifted by half a
!  rectangle in both angles, and patches (k-1)*npatches/ntor+1 to
!  k*npatches/ntor form torus k, which place_torus moves to its place
!  among the interlocking tori.
!
!  Input arguments:
!    - nuv: integer *8 (2)
!        number of rectangles in s and in t
!    - norder: integer *8
!        order of the patches
!    - npatches: integer *8
!        number of patches, 2 ntor nuv(1) nuv(2)
!    - npts: integer *8
!        number of nodes
!    - ntor: integer *8
!        number of tori
!    - a: real *8
!        major radius
!    - b: real *8
!        mean minor radius
!    - w: real *8
!        amplitude of the warp of the minor radius
!
!  Output arguments:
!    - norders: integer *8 (npatches)
!        order of every patch
!    - ixyzs: integer *8 (npatches+1)
!        first node of every patch
!    - iptype: integer *8 (npatches)
!        type of every patch
!    - srcvals: real *8 (12,npts)
!        nodes, tangents and unit normals
!
    integer(8), intent(in) :: nuv(2), norder, npatches, npts, ntor
    real(8), intent(in) :: a, b, w
    integer(8), intent(out) :: norders(npatches), ixyzs(npatches+1)
    integer(8), intent(out) :: iptype(npatches)
    real(8), intent(out) :: srcvals(12,npts)
    real(8), allocatable :: skel(:,:,:), uvs(:,:), wts(:)
    real(8) :: dst(3,2), duv(3,2), s, t, s0, t0, ds(2), dt(2), so, to
    integer(8) :: npols, nb, k, jb, j, l, i

    npols = (norder+1)*(norder+2)/2
    nb = 2*nuv(1)*nuv(2)
    allocate(skel(3,3,nb), uvs(2,npols), wts(npols))
    call drq_vr_nodes_wts(norder, npols, uvs, wts)
    call drq_startorus_skel(nuv, nb, skel)
    so = pi/nuv(1)
    to = pi/nuv(2)
    do k = 1, ntor
       do jb = 1, nb
          j = (k-1)*nb + jb
          norders(j) = norder
          iptype(j) = 1
          ixyzs(j) = (j-1)*npols + 1
          s0 = skel(1,1,jb) + so
          t0 = skel(2,1,jb) + to
          ds = [skel(1,2,jb)-skel(1,1,jb), skel(1,3,jb)-skel(1,1,jb)]
          dt = [skel(2,2,jb)-skel(2,1,jb), skel(2,3,jb)-skel(2,1,jb)]
          do l = 1, npols
             i = ixyzs(j) + l - 1
             s = s0 + uvs(1,l)*ds(1) + uvs(2,l)*ds(2)
             t = t0 + uvs(1,l)*dt(1) + uvs(2,l)*dt(2)
             call torus_eval(s, t, a, b, w, srcvals(1,i), dst)
             duv(:,1) = dst(:,1)*ds(1) + dst(:,2)*dt(1)
             duv(:,2) = dst(:,1)*ds(2) + dst(:,2)*dt(2)
             call place_torus(k, srcvals(1,i), duv)
             call fill_normal(srcvals(1,i), duv)
          enddo
       enddo
    enddo
    ixyzs(npatches+1) = npts + 1
  end subroutine torus_patches

  subroutine torus_eval(s, t, a, b, w, xyz, dst)
!
!  This subroutine evaluates the torus of torus_patches at the poloidal
!  angle s and the toroidal angle t: with f = b + w cos(wm s + wn t) and
!  rho = a + f cos(s), xyz = (rho cos(t), rho sin(t), f sin(s)), and
!  dst(:,1) and dst(:,2) are the derivatives of xyz in s and t.
!
    real(8), intent(in) :: s, t, a, b, w
    real(8), intent(out) :: xyz(3), dst(3,2)
    real(8) :: f, fs, ft, rho, rhos, rhot, ph
    ph = wn*t + wm*s
    f = b + w*cos(ph)
    fs = -w*wm*sin(ph)
    ft = -w*wn*sin(ph)
    rho = a + f*cos(s)
    rhos = fs*cos(s) - f*sin(s)
    rhot = ft*cos(s)
    xyz = [rho*cos(t), rho*sin(t), f*sin(s)]
    dst(:,1) = [rhos*cos(t), rhos*sin(t), fs*sin(s) + f*cos(s)]
    dst(:,2) = [rhot*cos(t) - rho*sin(t), rhot*sin(t) + rho*cos(t), &
         ft*sin(s)]
  end subroutine torus_eval

  subroutine place_torus(k, xyz, duv)
!
!  This subroutine moves the point xyz of torus k of the interlocking
!  tori, with its tangents duv, to its place: tori 2 and 4 are rotated
!  by (y,z) -> (z,-y), and torus k is shifted by (k-1)*tshift along x.
!
    integer(8), intent(in) :: k
    real(8), intent(inout) :: xyz(3), duv(3,2)
    real(8) :: y
    integer(8) :: j
    if (mod(k,2_8) == 0) then
       y = xyz(2)
       xyz(2) = xyz(3)
       xyz(3) = -y
       do j = 1, 2
          y = duv(2,j)
          duv(2,j) = duv(3,j)
          duv(3,j) = -y
       enddo
    endif
    xyz(1) = xyz(1) + (k-1)*tshift
  end subroutine place_torus

  subroutine cushion(n, norder, npatches, npts, norders, ixyzs, iptype, &
       srcvals)
!
!  This subroutine discretizes the cushion f(q) q, |q| = 1, with
!  f(q) = sqrt(0.8 + 8 q_y^2 q_z^2), on the 12 n^2 patches of order
!  norder of the cubed sphere (drq_cuboid_skel, drq_ellipsoid_eval).
!
!  Input arguments:
!    - n: integer *8
!        mesh parameter
!    - norder: integer *8
!        order of the patches
!    - npatches: integer *8
!        number of patches, 12 n^2
!    - npts: integer *8
!        number of nodes
!
!  Output arguments:
!    - norders: integer *8 (npatches)
!        order of every patch
!    - ixyzs: integer *8 (npatches+1)
!        first node of every patch
!    - iptype: integer *8 (npatches)
!        type of every patch
!    - srcvals: real *8 (12,npts)
!        nodes, tangents and unit normals
!
    integer(8), intent(in) :: n, norder, npatches, npts
    integer(8), intent(out) :: norders(npatches), ixyzs(npatches+1)
    integer(8), intent(out) :: iptype(npatches)
    real(8), intent(out) :: srcvals(12,npts)
    real(8), allocatable :: skel(:,:,:), uvs(:,:), wts(:)
    real(8) :: h, abc(3), c0(3), p4(1), q(3), dq(3,2), duv(3,2), f, gf(3)
    integer(8) :: npols, j, l, i, k

    npols = (norder+1)*(norder+2)/2
    allocate(skel(3,3,npatches), uvs(2,npols), wts(npols))
    call drq_vr_nodes_wts(norder, npols, uvs, wts)
    h = 1/sqrt(3.0d0)
    call drq_cuboid_skel(h, h, h, n, n, n, npatches, skel)
    abc = 1
    c0 = 0
    p4 = 0
    do j = 1, npatches
       norders(j) = norder
       iptype(j) = 1
       ixyzs(j) = (j-1)*npols + 1
       do l = 1, npols
          i = ixyzs(j) + l - 1
          call drq_ellipsoid_eval(j, uvs(1,l), uvs(2,l), q, dq, &
               skel, abc, c0, p4)
          f = sqrt(0.8d0 + 8*q(2)**2*q(3)**2)
          gf = [0.0d0, 8*q(2)*q(3)**2/f, 8*q(2)**2*q(3)/f]
          srcvals(1:3,i) = f*q
          do k = 1, 2
             duv(:,k) = f*dq(:,k) + dot_product(gf, dq(:,k))*q
          enddo
          call fill_normal(srcvals(1,i), duv)
       enddo
    enddo
    ixyzs(npatches+1) = npts + 1
  end subroutine cushion

  subroutine geom_torus_adaptive(p, n, d, alpha, npatches, norders, &
       ixyzs, iptype, npts, srcvals, srccoefs, icomp, ilevs, xs, ier)
!
!  This subroutine builds the adaptive mesh of the warped torus refined
!  toward the point source xs, which lies at distance d inside the
!  surface on the normal through the surface point of angles
!  (s,t) = (0.5,0.3).  The base mesh is that of geom_build with the
!  mesh parameter n.  A patch is divided into four by the midpoints of
!  its edges in the parameter plane while its diameter exceeds
!  alpha*dist/n, dist being its distance from xs.  The mesh is then 2:1
!  balanced: of two patches that touch in the parameter plane and whose
!  levels differ by two or more, the coarser one is divided, until no
!  such pair remains.  The level of a patch is the number of divisions
!  that produced it.
!
!  Input arguments:
!    - p: integer *8
!        node order (patch order p-1)
!    - n: integer *8
!        mesh parameter of the base mesh
!    - d: real *8
!        distance of the source from the surface
!    - alpha: real *8
!        refinement factor
!
!  Output arguments:
!    - npatches: integer *8
!        number of patches
!    - norders: integer *8 (:), allocatable
!        order p-1 of every patch
!    - ixyzs: integer *8 (:), allocatable
!        first node of every patch, as in geom_build
!    - iptype: integer *8 (:), allocatable
!        type of every patch, 1
!    - npts: integer *8
!        number of surface nodes
!    - srcvals: real *8 (:,:), allocatable
!        nodes, tangents and unit outward normals, as in geom_build
!    - srccoefs: real *8 (:,:), allocatable
!        Koornwinder coefficients, as in geom_build
!    - icomp: integer *8 (:), allocatable
!        connected component of every patch, 1
!    - ilevs: integer *8 (:), allocatable
!        level of every patch
!    - xs: real *8 (3)
!        the point source
!    - ier: integer *8
!        error code of drq_srccoefs (0 on success)
!
    integer(8), intent(in) :: p, n
    real(8), intent(in) :: d, alpha
    integer(8), intent(out) :: npatches, npts, ier
    integer(8), allocatable, intent(out) :: norders(:), ixyzs(:), iptype(:)
    integer(8), allocatable, intent(out) :: icomp(:), ilevs(:)
    real(8), allocatable, intent(out) :: srcvals(:,:), srccoefs(:,:)
    real(8), intent(out) :: xs(3)
    integer(8), allocatable :: lp(:), lv(:), lpn(:), lvn(:)
    real(8), allocatable :: lc(:,:,:), lcn(:,:,:), skel(:,:,:), uvs(:,:)
    real(8), allocatable :: wts(:), cen(:,:), rad(:), dist(:)
    logical, allocatable :: split(:)
    real(8) :: x0(3), dst(3,2), nrm(3), core(3), m(2,3), e(2,2), xv(3,7)
    real(8) :: ds(2), dt(2), s0, t0, ub, vb, s, t, sd(2), td(2), duv(3,2)
    real(8), allocatable :: vst(:,:,:)
    integer(8) :: nuv(2), nb, nl, norder, npols, j, k, l, i, jb, nsplit

    ier = 0
    norder = p - 1
    npols = p*(p+1)/2
!  the source, at distance d inside the surface on the outward normal
!  nrm at x0
    call torus_eval(0.5d0, 0.3d0, wa, wb, wc, x0, dst)
    nrm = [dst(2,1)*dst(3,2) - dst(3,1)*dst(2,2), &
         dst(3,1)*dst(1,2) - dst(1,1)*dst(3,2), &
         dst(1,1)*dst(2,2) - dst(2,1)*dst(1,2)]
    nrm = nrm/sqrt(sum(nrm**2))
    core = [wa*cos(0.3d0), wa*sin(0.3d0), 0.0d0]
    if (dot_product(nrm, x0-core) < 0) nrm = -nrm
    xs = x0 - d*nrm

!  the nl leaves of the refinement: leaf j lies in the triangle lp(j) of
!  the base mesh, has the level lv(j), and has the corners lc(:,k,j) in
!  the parameter triangle of its base triangle
    nuv = [6*n, 12*n]
    nb = 2*nuv(1)*nuv(2)
    allocate(skel(3,3,nb))
    call drq_startorus_skel(nuv, nb, skel)
    nl = nb
    allocate(lp(nl), lv(nl), lc(2,3,nl))
    do j = 1, nl
       lp(j) = j
       lv(j) = 0
       lc(:,:,j) = reshape([0.0d0, 0.0d0, 1.0d0, 0.0d0, 0.0d0, 1.0d0], &
            [2,3])
    enddo
    do
!  mark the leaves whose diameter exceeds alpha*dist/n, both measured at
!  the vertices, the midpoints of the edges and the centroid of a leaf
       allocate(cen(3,nl), rad(nl), dist(nl), split(nl))
       do j = 1, nl
          m(:,1) = (lc(:,1,j) + lc(:,2,j))/2
          m(:,2) = (lc(:,2,j) + lc(:,3,j))/2
          m(:,3) = (lc(:,3,j) + lc(:,1,j))/2
          do k = 1, 3
             call leaf_point(lp(j), lc(1,k,j), lc(2,k,j), xv(:,k))
             call leaf_point(lp(j), m(1,k), m(2,k), xv(:,3+k))
          enddo
          call leaf_point(lp(j), sum(lc(1,:,j))/3, sum(lc(2,:,j))/3, &
               xv(:,7))
          cen(:,j) = xv(:,7)
          rad(j) = 0
          dist(j) = huge(1.0d0)
          do k = 1, 7
             rad(j) = max(rad(j), sqrt(sum((xv(:,k)-cen(:,j))**2)))
             dist(j) = min(dist(j), sqrt(sum((xv(:,k)-xs)**2)))
          enddo
          split(j) = 2*rad(j) > alpha*dist(j)/n
       enddo
!  once no leaf is marked toward the source, 2:1 balance: mark the
!  coarser of two touching leaves whose levels differ by two or more
       if (.not. any(split)) then
          allocate(vst(2,3,nl))
          do j = 1, nl
             call base_map(lp(j), s0, t0, ds, dt)
             do k = 1, 3
                vst(1,k,j) = s0 + lc(1,k,j)*ds(1) + lc(2,k,j)*ds(2)
                vst(2,k,j) = t0 + lc(1,k,j)*dt(1) + lc(2,k,j)*dt(2)
             enddo
          enddo
          do j = 1, nl
             do i = 1, nl
                if (lv(i) > lv(j) - 2 .or. split(i)) cycle
                if (sqrt(sum((cen(:,i)-cen(:,j))**2)) > &
                     1.1d0*(rad(i) + rad(j))) cycle
                if (touch_st(vst(:,:,i), vst(:,:,j)) .or. &
                     touch_st(vst(:,:,j), vst(:,:,i))) split(i) = .true.
             enddo
          enddo
          deallocate(vst)
       endif
!  divide the marked leaves into four by the midpoints of their edges
       nsplit = count(split)
       if (nsplit == 0) exit
       allocate(lpn(nl+3*nsplit), lvn(nl+3*nsplit), lcn(2,3,nl+3*nsplit))
       k = 0
       do j = 1, nl
          if (.not. split(j)) then
             k = k + 1
             lpn(k) = lp(j)
             lvn(k) = lv(j)
             lcn(:,:,k) = lc(:,:,j)
             cycle
          endif
          m(:,1) = (lc(:,1,j) + lc(:,2,j))/2
          m(:,2) = (lc(:,2,j) + lc(:,3,j))/2
          m(:,3) = (lc(:,3,j) + lc(:,1,j))/2
          lpn(k+1:k+4) = lp(j)
          lvn(k+1:k+4) = lv(j) + 1
          lcn(:,:,k+1) = reshape([lc(:,1,j), m(:,1), m(:,3)], [2,3])
          lcn(:,:,k+2) = reshape([m(:,1), lc(:,2,j), m(:,2)], [2,3])
          lcn(:,:,k+3) = reshape([m(:,3), m(:,2), lc(:,3,j)], [2,3])
          lcn(:,:,k+4) = m
          k = k + 4
       enddo
       nl = k
       call move_alloc(lpn, lp)
       call move_alloc(lvn, lv)
       call move_alloc(lcn, lc)
       deallocate(cen, rad, dist, split)
    enddo

!  the patches: the leaves sampled at the Vioreanu-Rokhlin nodes
    npatches = nl
    npts = npatches*npols
    allocate(norders(npatches), ixyzs(npatches+1), iptype(npatches))
    allocate(icomp(npatches), ilevs(npatches))
    allocate(srcvals(12,npts), srccoefs(9,npts), uvs(2,npols), wts(npols))
    call drq_vr_nodes_wts(norder, npols, uvs, wts)
    icomp = 1
    ilevs = lv(1:nl)
    do j = 1, npatches
       norders(j) = norder
       iptype(j) = 1
       ixyzs(j) = (j-1)*npols + 1
       jb = lp(j)
       call base_map(jb, s0, t0, ds, dt)
       e(:,1) = lc(:,2,j) - lc(:,1,j)
       e(:,2) = lc(:,3,j) - lc(:,1,j)
       sd = [dot_product(ds, e(:,1)), dot_product(ds, e(:,2))]
       td = [dot_product(dt, e(:,1)), dot_product(dt, e(:,2))]
       do l = 1, npols
          i = ixyzs(j) + l - 1
          ub = lc(1,1,j) + uvs(1,l)*e(1,1) + uvs(2,l)*e(1,2)
          vb = lc(2,1,j) + uvs(1,l)*e(2,1) + uvs(2,l)*e(2,2)
          s = s0 + ub*ds(1) + vb*ds(2)
          t = t0 + ub*dt(1) + vb*dt(2)
          call torus_eval(s, t, wa, wb, wc, srcvals(1,i), dst)
          duv(:,1) = dst(:,1)*sd(1) + dst(:,2)*td(1)
          duv(:,2) = dst(:,1)*sd(2) + dst(:,2)*td(2)
          call fill_normal(srcvals(1,i), duv)
       enddo
    enddo
    ixyzs(npatches+1) = npts + 1
    call drq_srccoefs(npatches, norders, ixyzs, iptype, &
         npts, srcvals, srccoefs, ier)

  contains

    subroutine base_map(jb, s0, t0, ds, dt)
!
!  The map of the parameter triangle of base triangle jb to the angles:
!  (u,v) -> (s0 + u ds(1) + v ds(2), t0 + u dt(1) + v dt(2)).
!
      integer(8), intent(in) :: jb
      real(8), intent(out) :: s0, t0, ds(2), dt(2)
      s0 = skel(1,1,jb) + pi/nuv(1)
      t0 = skel(2,1,jb) + pi/nuv(2)
      ds = [skel(1,2,jb)-skel(1,1,jb), skel(1,3,jb)-skel(1,1,jb)]
      dt = [skel(2,2,jb)-skel(2,1,jb), skel(2,3,jb)-skel(2,1,jb)]
    end subroutine base_map

    subroutine leaf_point(jb, u, v, x)
!
!  The point x of the warped torus at the point (u,v) of the parameter
!  triangle of base triangle jb.
!
      integer(8), intent(in) :: jb
      real(8), intent(in) :: u, v
      real(8), intent(out) :: x(3)
      real(8) :: a0, b0, a(2), b(2), dd(3,2)
      call base_map(jb, a0, b0, a, b)
      call torus_eval(a0 + u*a(1) + v*a(2), b0 + u*b(1) + v*b(2), wa, wb, &
           wc, x, dd)
    end subroutine leaf_point

    logical function touch_st(a, b)
!
!  Whether a vertex of the triangle b in the plane of the angles (s,t)
!  lies on an edge of the triangle a, up to the periods 2 pi of both
!  angles.
!
      real(8), intent(in) :: a(2,3), b(2,3)
      real(8) :: q(2), e(2), w
      integer(8) :: ia, ib, iv, ie
      touch_st = .true.
      do ia = -1, 1
         do ib = -1, 1
            do iv = 1, 3
               q = b(:,iv) + 2*pi*[ia, ib]
               do ie = 1, 3
                  e = a(:,mod(ie,3_8)+1) - a(:,ie)
                  w = min(max(dot_product(q-a(:,ie), e)/sum(e**2), &
                       0.0d0), 1.0d0)
                  if (sqrt(sum((q - a(:,ie) - w*e)**2)) < 1.0d-9) return
               enddo
            enddo
         enddo
      enddo
      touch_st = .false.
    end function touch_st

  end subroutine geom_torus_adaptive

  subroutine geom_go3(fname, p, npatches, norders, ixyzs, iptype, npts, &
       srcvals, srccoefs, icomp, ilevs, nb, ier)
!
!  This subroutine builds a 2:1 balanced adaptive mesh from the fmm3dbie
!  .go3 file fname (the order of the patches, their number nb, then the
!  12 rows of srcvals, row by row).  The positions on each patch of the
!  file are interpolated by a polynomial, from which the derivatives and
!  the normals are rebuilt, oriented as the normals of the file.  The
!  radius r of a patch is the largest distance from its center to its
!  vertices and the midpoints of its edges, and a patch of the file gets
!  the level floor(log2(rmax/r)), rmax the largest radius.  Patches are
!  then divided into four by the midpoints of their edges, on the same
!  polynomial surface, until no two patches whose levels differ by two
!  or more touch, as in geom_torus_adaptive.  Since the patches of the
!  file meet with small gaps, two patches touch when a vertex of one
!  lies within one percent of the smaller radius of an edge of the
!  other.  The patches are sampled at the nodes of node order p, so that
!  the surface does not depend on p.
!
!  Input arguments:
!    - fname: character *(*)
!        the .go3 file
!    - p: integer *8
!        node order of the patches, at least the order of the patches
!        of the file plus one
!
!  Output arguments:
!    - npatches: integer *8
!        number of patches
!    - norders: integer *8 (:), allocatable
!        order p-1 of every patch
!    - ixyzs: integer *8 (:), allocatable
!        first node of every patch, as in geom_build
!    - iptype: integer *8 (:), allocatable
!        type of every patch, 1
!    - npts: integer *8
!        number of surface nodes
!    - srcvals: real *8 (:,:), allocatable
!        nodes, tangents and unit normals, as in geom_build
!    - srccoefs: real *8 (:,:), allocatable
!        Koornwinder coefficients, as in geom_build
!    - icomp: integer *8 (:), allocatable
!        connected component of every patch, 1
!    - ilevs: integer *8 (:), allocatable
!        level of every patch
!    - nb: integer *8
!        number of patches of the file
!    - ier: integer *8
!        error code: 0 on success, 1 if the file cannot be opened, 2 if
!        p is below the order of the file plus one; otherwise that of
!        drq_srccoefs
!
    character(*), intent(in) :: fname
    integer(8), intent(in) :: p
    integer(8), intent(out) :: npatches, npts, nb, ier
    integer(8), allocatable, intent(out) :: norders(:), ixyzs(:), iptype(:)
    integer(8), allocatable, intent(out) :: icomp(:), ilevs(:)
    real(8), allocatable, intent(out) :: srcvals(:,:), srccoefs(:,:)
    integer(8), allocatable :: lp(:), lv(:), lpn(:), lvn(:)
    real(8), allocatable :: lc(:,:,:), lcn(:,:,:), uvs(:,:), umat(:,:)
    real(8), allocatable :: v0(:,:), cb(:,:,:), pols(:), ders(:,:)
    real(8), allocatable :: cen(:,:), rad(:), uvp(:,:)
    logical, allocatable :: split(:)
    real(8) :: m(2,3), e(2,2), xv(3,7), duv(3,2), dxb(3,2), c(3), rmax
    real(8) :: uv(2), s
    integer(8) :: norder, npols, nl, j, k, l, i, jb, nsplit, i0, npolp
    integer :: iu, ios

    ier = 0
!  read the file
    open(newunit=iu, file=fname, status='old', action='read', iostat=ios)
    if (ios /= 0) then
       ier = 1
       return
    endif
    read(iu,*) norder
    read(iu,*) nb
    npols = (norder+1)*(norder+2)/2
    if (p < norder + 1) then
       ier = 2
       close(iu)
       return
    endif
    allocate(v0(12,nb*npols))
    do k = 1, 12
       read(iu,*) (v0(k,i), i = 1, nb*npols)
    enddo
    close(iu)

!  the Koornwinder coefficients cb of the positions on every patch of
!  the file, and the leaves lp, lv and lc as in geom_torus_adaptive,
!  each a patch of the file at first
    allocate(uvs(2,npols), umat(npols,npols), pols(npols), ders(2,npols))
    allocate(cb(npols,3,nb))
    call drq_vr_nodes(norder, npols, uvs)
    call drq_koorn_vals2coefs(norder, npols, uvs, umat)
    nl = nb
    allocate(lp(nl), lv(nl), lc(2,3,nl))
    do jb = 1, nb
       i0 = (jb-1)*npols
       do k = 1, 3
          cb(:,k,jb) = matmul(umat, v0(k,i0+1:i0+npols))
       enddo
       lp(jb) = jb
       lv(jb) = 0
!  reverse the parametrization where it disagrees with the file normal
       call base_eval(jb, uvs(:,1), c, dxb)
       c = cross(dxb(:,1), dxb(:,2))
       if (dot_product(c, v0(10:12,i0+1)) > 0) then
          lc(:,:,jb) = reshape([0.0d0, 0.0d0, 1.0d0, 0.0d0, 0.0d0, 1.0d0], &
               [2,3])
       else
          lc(:,:,jb) = reshape([0.0d0, 0.0d0, 0.0d0, 1.0d0, 1.0d0, 0.0d0], &
               [2,3])
       endif
    enddo
    deallocate(v0)

    do
!  center and radius of every leaf, and the levels of the patches of
!  the file
       allocate(cen(3,nl), rad(nl), split(nl))
       do j = 1, nl
          m(:,1) = (lc(:,1,j) + lc(:,2,j))/2
          m(:,2) = (lc(:,2,j) + lc(:,3,j))/2
          m(:,3) = (lc(:,3,j) + lc(:,1,j))/2
          do k = 1, 3
             call base_eval(lp(j), lc(:,k,j), xv(:,k), dxb)
             call base_eval(lp(j), m(:,k), xv(:,3+k), dxb)
          enddo
          uv = [sum(lc(1,:,j)), sum(lc(2,:,j))]/3
          call base_eval(lp(j), uv, xv(:,7), dxb)
          cen(:,j) = xv(:,7)
          rad(j) = 0
          do k = 1, 7
             rad(j) = max(rad(j), sqrt(sum((xv(:,k)-cen(:,j))**2)))
          enddo
       enddo
       if (nl == nb) then
          rmax = maxval(rad)
          do j = 1, nl
             lv(j) = int(log(rmax/rad(j))/log(2.0d0), 8)
          enddo
       endif
!  2:1 balance: mark the coarser of two touching leaves whose levels
!  differ by two or more
       split = .false.
       do j = 1, nl
          if (lv(j) < 2) cycle
          do i = 1, nl
             if (lv(i) > lv(j) - 2 .or. split(i)) cycle
             s = 1.1d0*(rad(i) + rad(j))
             if (sum((cen(:,i)-cen(:,j))**2) > s**2) cycle
             if (touch_go3(i, j) .or. touch_go3(j, i)) split(i) = .true.
          enddo
       enddo
!  divide the marked leaves into four by the midpoints of their edges
       nsplit = count(split)
       if (nsplit == 0) exit
       allocate(lpn(nl+3*nsplit), lvn(nl+3*nsplit), lcn(2,3,nl+3*nsplit))
       k = 0
       do j = 1, nl
          if (.not. split(j)) then
             k = k + 1
             lpn(k) = lp(j)
             lvn(k) = lv(j)
             lcn(:,:,k) = lc(:,:,j)
             cycle
          endif
          m(:,1) = (lc(:,1,j) + lc(:,2,j))/2
          m(:,2) = (lc(:,2,j) + lc(:,3,j))/2
          m(:,3) = (lc(:,3,j) + lc(:,1,j))/2
          lpn(k+1:k+4) = lp(j)
          lvn(k+1:k+4) = lv(j) + 1
          lcn(:,:,k+1) = reshape([lc(:,1,j), m(:,1), m(:,3)], [2,3])
          lcn(:,:,k+2) = reshape([m(:,1), lc(:,2,j), m(:,2)], [2,3])
          lcn(:,:,k+3) = reshape([m(:,3), m(:,2), lc(:,3,j)], [2,3])
          lcn(:,:,k+4) = m
          k = k + 4
       enddo
       nl = k
       call move_alloc(lpn, lp)
       call move_alloc(lvn, lv)
       call move_alloc(lcn, lc)
       deallocate(cen, rad, split)
    enddo

!  the patches: the leaves sampled at the nodes of node order p
    npatches = nl
    npolp = p*(p+1)/2
    npts = npatches*npolp
    allocate(norders(npatches), ixyzs(npatches+1), iptype(npatches))
    allocate(icomp(npatches), ilevs(npatches))
    allocate(srcvals(12,npts), srccoefs(9,npts), uvp(2,npolp))
    call drq_vr_nodes(p-1, npolp, uvp)
    icomp = 1
    ilevs = lv(1:nl)
    do j = 1, npatches
       norders(j) = p - 1
       iptype(j) = 1
       ixyzs(j) = (j-1)*npolp + 1
       e(:,1) = lc(:,2,j) - lc(:,1,j)
       e(:,2) = lc(:,3,j) - lc(:,1,j)
       do l = 1, npolp
          i = ixyzs(j) + l - 1
          uv = lc(:,1,j) + uvp(1,l)*e(:,1) + uvp(2,l)*e(:,2)
          call base_eval(lp(j), uv, srcvals(1:3,i), dxb)
          duv = matmul(dxb, e)
          call fill_normal(srcvals(1,i), duv)
       enddo
    enddo
    ixyzs(npatches+1) = npts + 1
    call drq_srccoefs(npatches, norders, ixyzs, iptype, &
         npts, srcvals, srccoefs, ier)

  contains

    subroutine base_eval(jb, uv, x, dx)
!
!  The point x of the polynomial surface of patch jb of the file at the
!  point uv of its parameter triangle, and its derivatives dx(:,1) and
!  dx(:,2) in u and v.
!
      integer(8), intent(in) :: jb
      real(8), intent(in) :: uv(2)
      real(8), intent(out) :: x(3), dx(3,2)
      integer(8) :: kk
      call drq_koorn_ders(uv, norder, npols, pols, ders)
      do kk = 1, 3
         x(kk) = dot_product(cb(:,kk,jb), pols)
         dx(kk,1) = dot_product(cb(:,kk,jb), ders(1,:))
         dx(kk,2) = dot_product(cb(:,kk,jb), ders(2,:))
      enddo
    end subroutine base_eval

    function cross(a, b) result(w)
!
!  The cross product a x b.
!
      real(8), intent(in) :: a(3), b(3)
      real(8) :: w(3)
      w = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), &
           a(1)*b(2) - a(2)*b(1)]
    end function cross

    logical function touch_go3(ia, ib)
!
!  Whether a vertex of leaf ib lies within one percent of the smaller
!  radius of the two leaves from an edge of leaf ia.  The distance to an
!  edge, a curve on the polynomial surface, is found from the closest of
!  17 points on it by five Gauss-Newton steps.
!
      integer(8), intent(in) :: ia, ib
      real(8) :: q(3), x(3), dx(3,2), de(2), t(3), uv(2), w, wb, d, db, tol
      integer(8) :: iv, ie, k
      tol = 1.0d-2*min(rad(ia), rad(ib))
      touch_go3 = .true.
      do iv = 1, 3
         call base_eval(lp(ib), lc(:,iv,ib), q, dx)
         do ie = 1, 3
            de = lc(:,mod(ie,3_8)+1,ia) - lc(:,ie,ia)
            db = huge(1.0d0)
            wb = 0
            do k = 0, 16
               w = k/16.0d0
               call base_eval(lp(ia), lc(:,ie,ia) + w*de, x, dx)
               d = sum((x-q)**2)
               if (d < db) then
                  db = d
                  wb = w
               endif
            enddo
            do k = 1, 5
               uv = lc(:,ie,ia) + wb*de
               call base_eval(lp(ia), uv, x, dx)
               t = matmul(dx, de)
               wb = min(max(wb - dot_product(x-q, t)/sum(t**2), 0.0d0), &
                    1.0d0)
            enddo
            call base_eval(lp(ia), lc(:,ie,ia) + wb*de, x, dx)
            if (sqrt(sum((x-q)**2)) < tol) return
         enddo
      enddo
      touch_go3 = .false.
    end function touch_go3

  end subroutine geom_go3

  subroutine fill_normal(sv, duv)
!
!  This subroutine stores the tangents duv(:,1) and duv(:,2) of a node
!  in sv(4:9) and the unit normal along duv(:,1) x duv(:,2) in
!  sv(10:12); sv(1:3), the node, is left as it is.
!
    real(8), intent(inout) :: sv(12)
    real(8), intent(in) :: duv(3,2)
    real(8) :: c(3)
    sv(4:6) = duv(:,1)
    sv(7:9) = duv(:,2)
    c = [duv(2,1)*duv(3,2) - duv(3,1)*duv(2,2), &
         duv(3,1)*duv(1,2) - duv(1,1)*duv(3,2), &
         duv(1,1)*duv(2,2) - duv(2,1)*duv(1,2)]
    sv(10:12) = c/sqrt(sum(c**2))
  end subroutine fill_normal

end module ex_geom
