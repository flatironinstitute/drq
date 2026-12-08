c
c  This file contains the mesh of a sphere and the routines it shares
c  with the ellipsoid of meshes.f.  As in fmm3dbie's get_sphere_npat,
c  the surface of a cube is divided into triangles, which are
c  projected radially onto the sphere.  drq_cuboid_skel, drq_rect_skel,
c  drq_quad_to_tris, drq_ellipsoid_eval and drq_cross_prod3d follow
c  fmm3dbie's xtri_get_rectparapiped, xtri_rectmesh_3d,
c  xtri_rectmesh0_3d, xtri_ellipsoid_eval and cross_prod3d.
c
c  User-callable routines:
c    - drq_sphere_mem: numbers of patches and nodes of a sphere
c    - drq_sphere: mesh of a sphere
c
c  Internal routines:
c    - drq_cuboid_skel: triangles of the surface of a box
c    - drq_rect_skel: triangles of a quadrilateral divided into
c        nu x nv quadrilaterals
c    - drq_quad_to_tris: the two triangles of a quadrilateral
c    - drq_ellipsoid_eval: point of an ellipsoid on a triangle of the
c        skeleton, and its derivatives
c    - drq_cross_prod3d: cross product
c
      subroutine drq_sphere_mem(a,na,norder,npatches,npts)
c
c  The numbers of patches and nodes of the mesh of a sphere built by
c  drq_sphere.
c
c  Input arguments:
c    - a: real *8
c        radius (not used)
c    - na: integer *8
c        number of squares along each edge of the cube
c    - norder: integer *8
c        order of the patches
c
c  Output arguments:
c    - npatches: integer *8
c        number of patches, 12*na**2
c    - npts: integer *8
c        number of nodes, npatches*(norder+1)*(norder+2)/2
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 na,norder,npatches,npts

      npatches = 12*na*na
      npts = npatches*(norder+1)*(norder+2)/2

      return
      end

C
C
C
      subroutine drq_sphere(a,na,c0,norder,npatches,npts,
     1     norders,ixyzs,iptype,srcvals,qwts,ier)
c
c  Mesh of the sphere of radius a centered at c0, as in fmm3dbie's
c  get_sphere_npat.  Each face of the cube [-h,h]**3, h = 1/sqrt(3),
c  is divided into na x na squares and each square into two
c  triangles; a point q of a triangle is mapped to c0 + a*q/|q|.  This
c  gives 12*na**2 curved triangular patches of order norder
c  (iptype = 1), each with npols = (norder+1)*(norder+2)/2 nodes, the
c  images of the Vioreanu-Rokhlin nodes of the reference triangle.
c  Patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1, with
c  ixyzs(i) = (i-1)*npols+1, and the normals point outward.  Call
c  drq_sphere_mem first for npatches and npts.
c
c  Input arguments:
c    - a: real *8
c        radius
c    - na: integer *8
c        number of squares along each edge of the cube
c    - c0: real *8 (3)
c        center
c    - norder: integer *8
c        order of the patches, 0 <= norder <= 20
c    - npatches: integer *8
c        number of patches, 12*na**2
c    - npts: integer *8
c        number of nodes, npatches*npols
c
c  Output arguments:
c    - norders: integer *8 (npatches)
c        order of each patch, norder
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, 1 (triangle with Vioreanu-Rokhlin nodes)
c    - srcvals: real *8 (12,npts)
c        at each node, the node (1:3), the derivatives dx/du (4:6) and
c        dx/dv (7:9) of the chart of its patch, and the unit normal
c        (10:12)
c    - qwts: real *8 (npts)
c        smooth quadrature weights: the Vioreanu-Rokhlin weights times
c        |dx/du x dx/dv|
c    - ier: integer *8
c        error code: 0 on success, 4 if a <= 0, na <= 0, norder < 0
c        or norder > 20, 8 if npatches or npts is not as above
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 na,norder,npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches)
      real *8 a,c0(3),srcvals(12,npts),qwts(npts)
      real *8, allocatable :: triaskel(:,:,:)
      real *8, allocatable :: uvs(:,:),wts(:)
      real *8 abc(3),dxyzduv(3,2),tmp(3),p4(1)
      real *8 h,ds

      ier = 0
      if (a.le.0.0d0 .or. na.le.0 .or. norder.lt.0 .or.
     1   norder.gt.20) then
         ier = 4
         return
      endif

      npols = (norder+1)*(norder+2)/2
      if (npatches.ne.12*na*na .or. npts.ne.npatches*npols) then
         ier = 8
         return
      endif

      allocate(triaskel(3,3,npatches))
      allocate(uvs(2,npols),wts(npols))

      call drq_vr_nodes_wts(norder,npols,uvs,wts)

      h = 1.0d0/dsqrt(3.0d0)
      call drq_cuboid_skel(h,h,h,na,na,na,
     1     npatches,triaskel)

      abc(1) = a
      abc(2) = a
      abc(3) = a
      p4(1) = 0.0d0

      do ipatch = 1,npatches
         norders(ipatch) = norder
         iptype(ipatch) = 1
         ixyzs(ipatch) = (ipatch-1)*npols + 1
         do inode = 1,npols
            ipt = ixyzs(ipatch) + inode - 1
            call drq_ellipsoid_eval(ipatch,uvs(1,inode),
     1         uvs(2,inode),srcvals(1,ipt),dxyzduv,triaskel,abc,c0,p4)
            srcvals(4,ipt) = dxyzduv(1,1)
            srcvals(5,ipt) = dxyzduv(2,1)
            srcvals(6,ipt) = dxyzduv(3,1)
            srcvals(7,ipt) = dxyzduv(1,2)
            srcvals(8,ipt) = dxyzduv(2,2)
            srcvals(9,ipt) = dxyzduv(3,2)
            call drq_cross_prod3d(srcvals(4,ipt),
     1         srcvals(7,ipt),tmp)
            ds = dsqrt(tmp(1)**2 + tmp(2)**2 + tmp(3)**2)
            srcvals(10,ipt) = tmp(1)/ds
            srcvals(11,ipt) = tmp(2)/ds
            srcvals(12,ipt) = tmp(3)/ds
            qwts(ipt) = ds*wts(inode)
         enddo
      enddo
      ixyzs(npatches+1) = npts + 1

      deallocate(triaskel)
      deallocate(uvs,wts)

      return
      end

C
C
C
      subroutine drq_cuboid_skel(a,b,c,na,nb,nc,
     1     npatches,triaskel)
c
c  The 4*(na*nb+na*nc+nb*nc) triangles of the surface of the box
c  [-a,a] x [-b,b] x [-c,c], face by face: z = -c and z = c divided
c  into na x nb rectangles, y = -b and y = b into na x nc, x = -a and
c  x = a into nb x nc, each rectangle into two triangles.  The vertices
c  of each triangle are ordered so that its normal points out of the
c  box.
c
c  Input arguments:
c    - a: real *8
c        half side length in x
c    - b: real *8
c        half side length in y
c    - c: real *8
c        half side length in z
c    - na: integer *8
c        number of intervals in x
c    - nb: integer *8
c        number of intervals in y
c    - nc: integer *8
c        number of intervals in z
c    - npatches: integer *8
c        number of triangles, 4*(na*nb+na*nc+nb*nc)
c
c  Output arguments:
c    - triaskel: real *8 (3,3,npatches)
c        triaskel(:,j,i) is vertex j of triangle i
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 na,nb,nc,npatches
      real *8 a,b,c,triaskel(3,3,npatches),vs(3,4),vcube(3,8)

      vcube(1,1) = -a
      vcube(2,1) = -b
      vcube(3,1) = -c
      vcube(1,2) =  a
      vcube(2,2) = -b
      vcube(3,2) = -c
      vcube(1,3) =  a
      vcube(2,3) =  b
      vcube(3,3) = -c
      vcube(1,4) = -a
      vcube(2,4) =  b
      vcube(3,4) = -c
      vcube(1,5) = -a
      vcube(2,5) = -b
      vcube(3,5) =  c
      vcube(1,6) =  a
      vcube(2,6) = -b
      vcube(3,6) =  c
      vcube(1,7) =  a
      vcube(2,7) =  b
      vcube(3,7) =  c
      vcube(1,8) = -a
      vcube(2,8) =  b
      vcube(3,8) =  c

      ntri = 0

      vs(1,1) = vcube(1,1)
      vs(2,1) = vcube(2,1)
      vs(3,1) = vcube(3,1)
      vs(1,2) = vcube(1,4)
      vs(2,2) = vcube(2,4)
      vs(3,2) = vcube(3,4)
      vs(1,3) = vcube(1,3)
      vs(2,3) = vcube(2,3)
      vs(3,3) = vcube(3,3)
      vs(1,4) = vcube(1,2)
      vs(2,4) = vcube(2,2)
      vs(3,4) = vcube(3,2)
      call drq_rect_skel(vs(1,1),vs(1,2),vs(1,3),
     1     vs(1,4),nb,na,npatches,triaskel(1,1,ntri+1))
      ntri = ntri + 2*na*nb

      do i = 1,4
         vs(1,i) = vcube(1,i+4)
         vs(2,i) = vcube(2,i+4)
         vs(3,i) = vcube(3,i+4)
      enddo
      call drq_rect_skel(vs(1,1),vs(1,2),vs(1,3),
     1     vs(1,4),na,nb,npatches,triaskel(1,1,ntri+1))
      ntri = ntri + 2*na*nb

      do i = 1,3
         vs(i,1) = vcube(i,1)
         vs(i,2) = vcube(i,2)
         vs(i,3) = vcube(i,6)
         vs(i,4) = vcube(i,5)
      enddo
      call drq_rect_skel(vs(1,1),vs(1,2),vs(1,3),
     1     vs(1,4),na,nc,npatches,triaskel(1,1,ntri+1))
      ntri = ntri + 2*na*nc

      do i = 1,3
         vs(i,1) = vcube(i,4)
         vs(i,2) = vcube(i,8)
         vs(i,3) = vcube(i,7)
         vs(i,4) = vcube(i,3)
      enddo
      call drq_rect_skel(vs(1,1),vs(1,2),vs(1,3),
     1     vs(1,4),nc,na,npatches,triaskel(1,1,ntri+1))
      ntri = ntri + 2*na*nc

      do i = 1,3
         vs(i,1) = vcube(i,1)
         vs(i,2) = vcube(i,5)
         vs(i,3) = vcube(i,8)
         vs(i,4) = vcube(i,4)
      enddo
      call drq_rect_skel(vs(1,1),vs(1,2),vs(1,3),
     1     vs(1,4),nc,nb,npatches,triaskel(1,1,ntri+1))
      ntri = ntri + 2*nb*nc

      do i = 1,3
         vs(i,1) = vcube(i,2)
         vs(i,2) = vcube(i,3)
         vs(i,3) = vcube(i,7)
         vs(i,4) = vcube(i,6)
      enddo
      call drq_rect_skel(vs(1,1),vs(1,2),vs(1,3),
     1     vs(1,4),nb,nc,npatches,triaskel(1,1,ntri+1))

      return
      end

C
C
C
      subroutine drq_rect_skel(v1,v2,v3,v4,nu,nv,
     1     npatches,triaskel)
c
c  The 2*nu*nv triangles of the quadrilateral v1,v2,v3,v4: the edges
c  v1-v2 and v4-v3 are divided into nu intervals, the edges v1-v4 and
c  v2-v3 into nv, and each of the nu x nv quadrilaterals into two
c  triangles (drq_quad_to_tris).
c
c  Input arguments:
c    - v1: real *8 (3)
c        first vertex
c    - v2: real *8 (3)
c        second vertex
c    - v3: real *8 (3)
c        third vertex
c    - v4: real *8 (3)
c        fourth vertex
c    - nu: integer *8
c        number of intervals along v1-v2
c    - nv: integer *8
c        number of intervals along v1-v4
c    - npatches: integer *8
c        last dimension of triaskel
c
c  Output arguments:
c    - triaskel: real *8 (3,3,npatches)
c        triaskel(:,j,i) is vertex j of triangle i, i = 1,...,2*nu*nv
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nu,nv,npatches
      real *8 triaskel(3,3,npatches),v1(3),v2(3),v3(3),v4(3)
      real *8 vl(3),vr(3),vb(3),vt(3)
      real *8 uvw1(3),uvw2(3),uvw3(3),uvw4(3)

      do i = 1,3
         vl(i) = v4(i) - v1(i)
         vr(i) = v3(i) - v2(i)
      enddo

      ntri = 0
      do i = 1,nv
         do k = 1,3
            uvw1(k) = v1(k) + (i-1)*vl(k)/(nv+0.0d0)
            uvw4(k) = uvw1(k) + vl(k)/(nv+0.0d0)
            vb(k) = v2(k) + (i-1)*vr(k)/(nv+0.0d0) - uvw1(k)
            vt(k) = uvw1(k) + vb(k) + vr(k)/(nv+0.0d0)
     1         - uvw4(k)
            uvw2(k) = uvw1(k) + vb(k)/(nu+0.0d0)
            uvw3(k) = uvw4(k) + vt(k)/(nu+0.0d0)
         enddo
         do j = 1,nu
            call drq_quad_to_tris(uvw1,uvw2,uvw3,uvw4,
     1         triaskel(1,1,ntri+1))
            ntri = ntri + 2
            do k = 1,3
               uvw1(k) = uvw2(k)
               uvw2(k) = uvw2(k) + vb(k)/(nu+0.0d0)
               uvw4(k) = uvw3(k)
               uvw3(k) = uvw3(k) + vt(k)/(nu+0.0d0)
            enddo
         enddo
      enddo

      return
      end

C
C
C
      subroutine drq_quad_to_tris(v1,v2,v3,v4,triaskel)
c
c  The triangles (v1,v2,v4) and (v3,v4,v2) of the quadrilateral
c  v1,v2,v3,v4, in triaskel(:,:,1) and triaskel(:,:,2).
c
c  Input arguments:
c    - v1: real *8 (3)
c        first vertex
c    - v2: real *8 (3)
c        second vertex
c    - v3: real *8 (3)
c        third vertex
c    - v4: real *8 (3)
c        fourth vertex
c
c  Output arguments:
c    - triaskel: real *8 (3,3,2)
c        triaskel(:,j,i) is vertex j of triangle i
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 v1(3),v2(3),v3(3),v4(3),triaskel(3,3,2)

      do i = 1,3
         triaskel(i,1,1) = v1(i)
         triaskel(i,2,1) = v2(i)
         triaskel(i,3,1) = v4(i)
         triaskel(i,1,2) = v3(i)
         triaskel(i,2,2) = v4(i)
         triaskel(i,3,2) = v2(i)
      enddo

      return
      end

C
C
C
      subroutine drq_ellipsoid_eval(itri,u,v,xyz,dxyzduv,
     1     triainfo,p2,p3,p4)
c
c  The point xyz = p2*q/|q| + p3 (componentwise product), where q is
c  the point with the local coordinates (u,v) of triangle itri of the
c  skeleton, and its derivatives dxyzduv(:,1) = dx/du and
c  dxyzduv(:,2) = dx/dv.
c
c  Input arguments:
c    - itri: integer *8
c        triangle of the skeleton
c    - u: real *8
c        first local coordinate
c    - v: real *8
c        second local coordinate
c    - triainfo: real *8 (3,3,*)
c        triangles of the skeleton (drq_cuboid_skel)
c    - p2: real *8 (3)
c        semi-axes
c    - p3: real *8 (3)
c        center
c    - p4: real *8 (*)
c        not used
c
c  Output arguments:
c    - xyz: real *8 (3)
c        point of the ellipsoid
c    - dxyzduv: real *8 (3,2)
c        dx/du and dx/dv
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 itri
      real *8 u,v,xyz(3),dxyzduv(3,2),triainfo(3,3,*)
      real *8 p2(3),p3(3),p4(*)

      x0 = triainfo(1,1,itri)
      y0 = triainfo(2,1,itri)
      z0 = triainfo(3,1,itri)
      x1 = triainfo(1,2,itri)
      y1 = triainfo(2,2,itri)
      z1 = triainfo(3,2,itri)
      x2 = triainfo(1,3,itri)
      y2 = triainfo(2,3,itri)
      z2 = triainfo(3,3,itri)

      x = x0 + u*(x1-x0) + v*(x2-x0)
      y = y0 + u*(y1-y0) + v*(y2-y0)
      z = z0 + u*(z1-z0) + v*(z2-z0)

      dxdu = x1 - x0
      dydu = y1 - y0
      dzdu = z1 - z0
      dxdv = x2 - x0
      dydv = y2 - y0
      dzdv = z2 - z0

      r = dsqrt(x*x + y*y + z*z)
      xyz(1) = p2(1)*x/r + p3(1)
      xyz(2) = p2(2)*y/r + p3(2)
      xyz(3) = p2(3)*z/r + p3(3)

      aa = x0*(x1-x0) + y0*(y1-y0) + z0*(z1-z0)
      bb = (x1-x0)*(x2-x0) + (y1-y0)*(y2-y0)
     1   + (z1-z0)*(z2-z0)
      cc = (x1-x0)*(x1-x0) + (y1-y0)*(y1-y0)
     1   + (z1-z0)*(z1-z0)
      drdu = (aa + v*bb + u*cc)/r

      ee = x0*(x2-x0) + y0*(y2-y0) + z0*(z2-z0)
      gg = (x2-x0)*(x2-x0) + (y2-y0)*(y2-y0)
     1   + (z2-z0)*(z2-z0)
      drdv = (ee + u*bb + v*gg)/r

      dxyzduv(1,1) = p2(1)*(r*dxdu - x*drdu)/r/r
      dxyzduv(2,1) = p2(2)*(r*dydu - y*drdu)/r/r
      dxyzduv(3,1) = p2(3)*(r*dzdu - z*drdu)/r/r
      dxyzduv(1,2) = p2(1)*(r*dxdv - x*drdv)/r/r
      dxyzduv(2,2) = p2(2)*(r*dydv - y*drdv)/r/r
      dxyzduv(3,2) = p2(3)*(r*dzdv - z*drdv)/r/r

      return
      end

C
C
C
      subroutine drq_cross_prod3d(x,y,z)
c
c  The cross product z = x x y.
c
c  Input arguments:
c    - x: real *8 (3)
c        first vector
c    - y: real *8 (3)
c        second vector
c
c  Output arguments:
c    - z: real *8 (3)
c        the cross product x x y
c
      implicit real *8 (a-h,o-z)
      real *8 x(3),y(3),z(3)

      z(1) = x(2)*y(3) - x(3)*y(2)
      z(2) = x(3)*y(1) - x(1)*y(3)
      z(3) = x(1)*y(2) - x(2)*y(1)

      return
      end
