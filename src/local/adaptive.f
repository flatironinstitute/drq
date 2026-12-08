c
c  This file contains the evaluation of the local parts on an adaptive
c  mesh, on which the patches have levels and the cutoff halves from one
c  level to the next, and the helpers for its patch-to-target lists.
c
c  Routines in this file:
c    - l3d_adap_eval: local parts and difference kernels on an adaptive
c        mesh, at targets on or off the surface
c    - l3d_adap_count: number of active nodes of the patches of a box
c    - l3d_adap_append: appends the active nodes of the patches of a box
c    - l3d_adap_targs: the targets of a patch that need a given term
c    - drq_near_list: patch-to-target list, built level by level
c    - drq_grow: enlarges an allocatable integer array
c
      subroutine l3d_adap_eval(delta0,kpatch,ibaselev,
     1   norder,npatches,npts,ixyzs,srccoefs,sigcoef_s,
     2   sigcoef_d,ntarg,targs,itargid,zeta,ioff,iregord,cms,radnear,
     3   dtab,nordd,nintd,tab,nord,nint,ctab,nfunc,nordc,
     4   nintc,wtab,wptab,nordw,nintw,smax,iker,slp,dlp,
     5   timeinfo,nnz,ier)
c
c  This subroutine adds at the targets the local parts of the
c  regularized potentials on an adaptive mesh, together with the
c  difference kernels that bring the residual kernels of the patches
c  near each target to one cutoff, without the factor 1/(4 pi).  Patch
c  j has the level l = kpatch(j) and the cutoff delta_l = delta0/2**l,
c  and R_l = (1-Phi(r/delta_l))/r is the residual kernel at the cutoff
c  delta_l.  Each target x gets the level kterm of the cutoff of its
c  local regularized kernel: without the difference kernel (option
c  ifdiff = 0, drq_get_ifdiff), the finest level of the patches whose
c  balls of radius radnear hold x; with it (ifdiff = 1), one more than
c  the finest level of the patches whose bounding balls lie within
c  smax*delta_l/2 of x, or than the finest level of the patches whose
c  balls of radius radnear hold x if there is no such patch.  The
c  routine then adds at x
c
c    (i)   on a patch of level kl < kterm, the difference kernels
c          R_k - R_(k+1), k = kl,...,kterm-1, each on the descendants
c          of the patch at level k-kl+1-ifdiff that meet the ball of
c          radius smax*delta_k about x, by the rule of node order p_sm
c          (drq_get_psm), or p_diff (drq_get_pdiff) if ifdiff = 1;
c    (ii)  on a patch of level kl <= kterm, the local regularized kernel
c          at delta_kterm, on the descendants at level
c          max(0,kterm-kl-ifdiff) that meet the ball of radius
c          smax*delta_kterm about x, by the rule of node order p_loc
c          (drq_get_ploc);
c    (iii) on a patch of level kp > kterm that meets the ball of radius
c          smax*delta_kterm about x, the local regularized kernel at
c          delta_kterm minus the difference kernels R_k - R_(k+1),
c          k = kterm,...,kp-1, on the patch itself by the rule of node
c          order p_loc.
c
c  With ioff = 0 the targets lie on the surface, and the local
c  regularized kernels are tabulated in tab.  With ioff = 1 they lie off
c  the surface, the local regularized kernel at x has the coefficients
c  of the scaled distance |zeta|/delta_kterm (l3d_off_coefs), and the
c  terms (ii) and (iii) are skipped if |zeta| >= smax*delta_kterm.  On a
c  2:1 balanced mesh, the level of the descendants is bounded
c  independently of the number of levels.
c
c  Input arguments:
c    - delta0: real *8
c        cutoff of the patches of level 0
c    - kpatch: integer *8 (npatches)
c        level of each patch
c    - ibaselev: integer *8
c        level of the given patches in their dyadic subdivision; the
c        levels of the descendants above are counted from it
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes, npatches*(norder+1)*(norder+2)/2
c    - ixyzs: integer *8 (npatches+1)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp and dlp, in 1..ntarg if ioff = 1
c    - zeta: real *8 (*)
c        signed distance of each target from its closest surface point,
c        positive on the side of the normal (used if ioff = 1)
c    - ioff: integer *8
c        0 targets on the surface, 1 targets off the surface
c    - iregord: integer *8
c        regularization order (used if ioff = 1)
c    - cms: real *8 (3,npatches)
c        patch centers
c    - radnear: real *8 (npatches)
c        radius about the center of each patch that holds its targets:
c        the patch radius plus smax*delta_l
c    - dtab: real *8 (nordd,nintd,2)
c        tables of the single and double layer difference kernels
c        R_l - R_(l+1) in units of delta_l, as the tables of l3d_loc_box
c    - nordd: integer *8
c        order of dtab
c    - nintd: integer *8
c        number of intervals of dtab
c    - tab: real *8 (nord,nint,2)
c        tables of the local regularized kernels on the surface (used if
c        ioff = 0)
c    - nord: integer *8
c        order of tab
c    - nint: integer *8
c        number of intervals of tab
c    - ctab: real *8 (nfunc,nordc,nintc)
c        table of the moment systems (l3d_off_coefs, used if ioff = 1)
c    - nfunc: integer *8
c        number of functions in ctab
c    - nordc: integer *8
c        order of ctab
c    - nintc: integer *8
c        number of intervals of ctab
c    - wtab: real *8 (nordw,nintw)
c        table of the window (l3d_off_eval, used if ioff = 1)
c    - wptab: real *8 (nordw,nintw)
c        table of the derivative of the window (used if ioff = 1)
c    - nordw: integer *8
c        order of wtab and wptab
c    - nintw: integer *8
c        number of intervals of wtab and wptab
c    - smax: real *8
c        support radius of the kernels in units of the cutoff
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c
c  Output arguments:
c    - timeinfo: real *8 (11)
c        set to zero on entry, then timings and counts as in
c        l3d_loc_eval, with the time of the terms (i) in timeinfo(11)
c    - nnz: integer *8
c        number of patch-target pairs of the list
c    - ier: integer *8
c        error code: 0 on success, 4 if delta0 <= 0, ibaselev < 0, or
c        smax <= 0, 8 if iker is not 1, 2, or 3, 9 if norder > 20, 16 if
c        the arrays of the subtriangles would be too large, or the code
c        of a routine called
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      interface
         subroutine drq_near_list(npatches,kpatch,cms,
     1      radnear,ntarg,targs,nnz,ptptr,ptlist,ier)
         integer *8 npatches,ntarg,nnz,ier,kpatch(npatches)
         real *8 cms(3,npatches),radnear(npatches),targs(3,ntarg)
         integer *8, allocatable :: ptptr(:),ptlist(:)
         end subroutine
      end interface
      integer *8 ibaselev,norder,npatches,npts,ntarg
      integer *8 nordd,nintd,nord,nint,iker,nnz,ier
      integer *8 ioff,iregord,nfunc,nordc,nintc,nordw,nintw
      integer *8 norderq,npolsq,ploc,norderd,npolsd,psm
      integer *8 itr,pdif,isub
      integer *8 kpatch(npatches),ixyzs(npatches+1)
      integer *8 itargid(ntarg)
      real *8 delta0,smax,srccoefs(9,npts)
      real *8 sigcoef_s(npts),sigcoef_d(npts),targs(3,ntarg)
      real *8 cms(3,npatches),radnear(npatches)
      real *8 dtab(nordd,nintd,2),tab(nord,nint,2)
      real *8 zeta(*),ctab(nfunc,nordc,nintc)
      real *8 wtab(nordw,nintw),wptab(nordw,nintw)
      real *8, allocatable :: coefs(:,:),coefh(:,:),hsq(:),hsgn(:)
      real *8, allocatable :: deltas(:)
      real *8 slp(*),dlp(*),timeinfo(11)
      integer *8, allocatable :: ptptr(:),ptlist(:),kterm(:),khalf(:)
      integer *8, allocatable :: trilev(:)
      real *8, allocatable :: vertsall(:,:,:),areas(:)
      real *8, allocatable :: uvs(:,:),wts(:),uvsq(:,:),wtsq(:)
      real *8, allocatable :: uvsd(:,:),wtsd(:)
      real *8, allocatable :: rat1(:,:),rat2(:,:,:),rsc1(:,:)
      real *8, allocatable :: polhit(:,:,:),polsrc(:,:,:)
      real *8, allocatable :: tloc(:,:),srcvals(:,:)
      real *8, allocatable :: srcpts(:,:),srcwts(:),sigs(:),sigd(:)
      real *8 t0,t1,t2,t3t,delta,rcut
      integer *8, allocatable :: id3(:),map3(:)
      integer *8, allocatable :: pp3(:),pl3(:),tid3(:),lz3(:)
      real *8, allocatable :: t3(:,:),cms3(:,:),rad3(:),tl3(:,:)
      integer *8, allocatable :: mark(:),tbid(:),tbk(:),tsid(:)
      integer *8, allocatable :: plist(:),pbox(:),ipaddr(:)
      integer *8, allocatable :: pstart(:),pcnt(:)
      real *8, allocatable :: tb(:,:),ts(:,:),pcl(:,:),tbz(:)
      real *8 ctr(3),bsz,cellsize

      ier = 0
      nnz = 0
      ifsrcalloc = 0
      do i = 1,11
         timeinfo(i) = 0.0d0
      enddo
      if (delta0.le.0.0d0 .or. ibaselev.lt.0 .or.
     1   smax.le.0.0d0) then
         ier = 4
         return
      endif
      if (iker.lt.1 .or. iker.gt.3) then
         ier = 8
         return
      endif

      t0 = drq_wtime()
      allocate(kterm(ntarg))
      do it = 1,ntarg
         kterm(it) = -1
      enddo
c     candidate pairs: the targets within radnear of each patch center
      call drq_near_list(npatches,kpatch,cms,radnear,ntarg,
     1   targs,nnz,ptptr,ptlist,ier)
      if (ier.ne.0) goto 900
      call drq_get_ifdiff(itr)
      call drq_get_pdiff(pdif)
      if (itr.ne.1) itr = 0
      isub = itr
c     the level kterm of each target; khalf is the finest level of the
c     patches whose bounding balls lie within smax*delta_l/2 of the
c     target (on a patch farther away, the residual kernel at the
c     target is the difference kernel of the patch itself)
      allocate(khalf(ntarg))
      do it = 1,ntarg
         khalf(it) = -1
      enddo
      do ipatch = 1,npatches
         kl = kpatch(ipatch)
         rp = radnear(ipatch) - smax*delta0/2.0d0**kl
         do jj = ptptr(ipatch),ptptr(ipatch+1)-1
            it = ptlist(jj)
            kterm(it) = max(kterm(it),kl)
            dlow = sqrt((targs(1,it)-cms(1,ipatch))**2
     1         + (targs(2,it)-cms(2,ipatch))**2
     2         + (targs(3,it)-cms(3,ipatch))**2) - rp
            if (dlow.lt.smax*delta0/2.0d0**(kl+1))
     1         khalf(it) = max(khalf(it),kl)
         enddo
      enddo
      do it = 1,ntarg
         if (itr.eq.1 .and. khalf(it).ge.0) kterm(it) = khalf(it)
         if (kterm(it).ge.0) kterm(it) = kterm(it) + itr
      enddo
      deallocate(khalf)
      t1 = drq_wtime()
      timeinfo(1) = timeinfo(1) + t1-t0
      if (nnz.le.0) goto 900

      npols = (norder+1)*(norder+2)/2
      norderq = min(20_8,norder+6_8)
      call drq_get_ploc(ploc)
      if (ploc.gt.0) norderq = ploc - 1
      if (norderq.lt.norder) norderq = norder
      if (norder.gt.20) then
         ier = 9
         goto 900
      endif
      timeinfo(10) = dble(norderq)
      call drq_tri_rule_mem(norderq,npolsq,ier)
      if (ier.ne.0) goto 900
c     rule of the difference kernels: p_sm, or p_diff if ifdiff = 1
      call drq_get_psm(psm)
      if (isub.eq.1) psm = pdif
      norderd = max(norder,psm-1)
      call drq_tri_rule_mem(norderd,npolsd,ier)
      if (ier.ne.0) goto 900
c     maxrel is the deepest level of the descendants that a term needs:
c     the term at klev vanishes on a patch whose bounding ball lies at
c     least smax*delta_klev from the target, and otherwise is integrated
c     on the descendants at level klev-kl+1-isub (kterm-kl-isub for the
c     local regularized kernel)
      maxrel = 0
      maxtarg = 0
      do ipatch = 1,npatches
         ntp = ptptr(ipatch+1) - ptptr(ipatch)
         maxtarg = max(maxtarg,ntp)
         kl = kpatch(ipatch)
         rp = radnear(ipatch) - smax*delta0/2.0d0**kl
         do jj = ptptr(ipatch),ptptr(ipatch+1)-1
            it = ptlist(jj)
            dlow = sqrt((targs(1,it)-cms(1,ipatch))**2
     1         + (targs(2,it)-cms(2,ipatch))**2
     2         + (targs(3,it)-cms(3,ipatch))**2) - rp
            do klev = kl,kterm(it)
               if (dlow.ge.smax*delta0/2.0d0**klev) exit
               if (klev.lt.kterm(it)) then
                  maxrel = max(maxrel,klev-kl+1-isub)
               else
                  maxrel = max(maxrel,klev-kl-isub)
               endif
            enddo
         enddo
      enddo
      if (maxtarg.le.0) goto 900

      if (ioff.eq.1) then
         allocate(coefs(6,ntarg),coefh(6,ntarg),hsq(ntarg))
         allocate(hsgn(ntarg),deltas(ntarg))
         do it = 1,ntarg
            deltas(it) = 1.0d-300
            if (kterm(it).ge.0) deltas(it) = delta0/2.0d0**kterm(it)
         enddo
         call l3d_off_coefs(iregord,iker,ntarg,
     1      itargid,zeta,deltas,ctab,nfunc,nordc,nintc,coefs,
     2      coefh,hsq,hsgn,ier)
         if (ier.ne.0) goto 900
      endif

      maxlev = ibaselev + maxrel
      ntreemax = 1
      npow = 1
      do ilev = 1,maxlev
         npow = 4*npow
         ntreemax = ntreemax + npow
      enddo
      memd = ntreemax*npols*npols
      if (memd.gt.80000000) then
         ier = 16
         goto 900
      endif

      allocate(trilev(ntreemax),vertsall(2,3,ntreemax))
      allocate(areas(maxlev+1),uvs(2,npols),wts(npols))
      allocate(uvsq(2,npolsq),wtsq(npolsq))
      allocate(uvsd(2,npolsd),wtsd(npolsd))
      allocate(rat1(2,0:norder),rat2(3,0:norder,0:norder))
      allocate(rsc1(0:norder,0:norder))
      allocate(polhit(npols,4,ntreemax))
      allocate(polsrc(npols,npols,ntreemax))
      allocate(tloc(3,maxtarg))

      call drq_vr_nodes_wts(norder,npols,uvs,wts)
      call drq_tri_rule(norderq,npolsq,uvsq,
     1   wtsq,ier)
      if (ier.ne.0) goto 900
      call drq_tri_rule(norderd,npolsd,uvsd,
     1   wtsd,ier)
      if (ier.ne.0) goto 900
      call drq_koornf_init(norder,rat1,rat2,rsc1)
      call drq_tri_tree(maxlev,norder,npols,uvs,
     1   ntreemax,ntree,trilev,vertsall,polhit,polsrc,rat1,
     2   rat2,rsc1,ier)
      if (ier.ne.0) goto 900
      areas(1) = 1.0d0
      do ilev = 1,maxlev
         areas(ilev+1) = 0.25d0*areas(ilev)
      enddo

c     terms (i) and (ii): the patches of each level are sorted into
c     boxes of the size of their support radius, and each term is
c     summed over the active nodes of all patches of a box at once, at
c     the union of their targets that need it; a target within the
c     support radius of a node of a patch is on the list of that patch,
c     and the kernels skip the other pairs
      t0 = drq_wtime()
      allocate(mark(ntarg),tb(3,ntarg),tbid(ntarg),tbk(ntarg))
      allocate(tbz(ntarg))
      allocate(ts(3,ntarg),tsid(ntarg))
      allocate(plist(npatches),pcl(3,npatches))
      allocate(pbox(npatches),ipaddr(npatches))
      do it = 1,ntarg
         mark(it) = 0
      enddo
      kmax = 0
      do ipatch = 1,npatches
         kmax = max(kmax,kpatch(ipatch))
      enddo
      markid = 0
      do kl = 0,kmax
         nl = 0
         do ipatch = 1,npatches
            if (kpatch(ipatch).eq.kl .and.
     1         ptptr(ipatch+1).gt.ptptr(ipatch)) then
               nl = nl + 1
               plist(nl) = ipatch
               pcl(1,nl) = cms(1,ipatch)
               pcl(2,nl) = cms(2,ipatch)
               pcl(3,nl) = cms(3,ipatch)
            endif
         enddo
         if (nl.eq.0) goto 320
         cellsize = smax*delta0/2.0d0**kl
         call drq_bbox(pcl,nl,pcl,nl,
     1      cellsize,ctr,bsz)
         nside = int(bsz/cellsize)
         if (nside.lt.1) nside = 1
         do while (nside*nside*nside.gt.2000000)
            nside = (nside+1)/2
         enddo
         nboxes0 = nside*nside*nside
         allocate(pstart(nboxes0),pcnt(nboxes0))
         call drq_patch_binsort(pcl,nl,ctr,bsz,nside,
     1      pbox,ipaddr,pstart,pcnt)
         do isbox = 1,nboxes0
            if (pcnt(isbox).le.0) goto 310
c           union of the targets of the patches in the box
            markid = markid + 1
            ntb = 0
            kmaxb = kl
            do jp = 1,pcnt(isbox)
               ipatch = plist(ipaddr(pstart(isbox)+jp-1))
               do jj = ptptr(ipatch),ptptr(ipatch+1)-1
                  it = ptlist(jj)
                  if (mark(it).ne.markid) then
                     mark(it) = markid
                     ntb = ntb + 1
                     tb(1,ntb) = targs(1,it)
                     tb(2,ntb) = targs(2,it)
                     tb(3,ntb) = targs(3,it)
                     tbid(ntb) = itargid(it)
                     tbk(ntb) = kterm(it)
                     tbz(ntb) = 0
                     if (ioff.eq.1) tbz(ntb) = abs(zeta(it))
                     kmaxb = max(kmaxb,kterm(it))
                  endif
               enddo
            enddo
            if (ntb.le.0) goto 310

c           (i): the difference kernels R_klev - R_(klev+1) at the
c           targets with kterm > klev, timed in timeinfo(11)
            t2 = drq_wtime()
            do klev = kl,kmaxb-1
               delta = delta0/2.0d0**klev
               rcut = smax*delta
               ilevcur = ibaselev + max(0_8,klev-kl+1-isub)
               nts = 0
               do i = 1,ntb
                  if (tbk(i).gt.klev) then
                     nts = nts + 1
                     ts(1,nts) = tb(1,i)
                     ts(2,nts) = tb(2,i)
                     ts(3,nts) = tb(3,i)
                     tsid(nts) = tbid(i)
                  endif
               enddo
               if (nts.le.0) goto 150
               call l3d_adap_count(isbox,pstart,pcnt,ipaddr,
     1            plist,ptptr,ptlist,kterm,zeta,ioff,klev,1_8,targs,
     1            tloc,
     2            ilevcur,rcut,npols,npts,ixyzs,srccoefs,ntree,trilev,
     3            polhit,polsrc,npolsd,nsrcmax,ier)
               if (ier.ne.0) goto 850
               if (nsrcmax.le.0) goto 150
               allocate(srcvals(12,nsrcmax),srcpts(3,nsrcmax))
               allocate(srcwts(nsrcmax),sigs(nsrcmax),sigd(nsrcmax))
               ifsrcalloc = 1
               nsrc = 0
               call l3d_adap_append(isbox,pstart,pcnt,ipaddr,
     1            plist,ptptr,ptlist,kterm,zeta,ioff,klev,1_8,targs,
     1            tloc,
     2            ilevcur,rcut,norder,npols,npts,ixyzs,srccoefs,
     3            sigcoef_s,sigcoef_d,ntree,trilev,vertsall,polhit,
     4            polsrc,areas(ilevcur+1),wts,npolsd,uvsd,wtsd,rat1,
     5            rat2,rsc1,nsrcmax,srcvals,srcpts,srcwts,sigs,
     6            sigd,nsrc,timeinfo,ier)
               if (ier.ne.0) goto 850
               if (nsrc.le.0) then
                  deallocate(srcvals,srcpts,srcwts,sigs,sigd)
                  ifsrcalloc = 0
                  goto 150
               endif
               call l3d_loc_direct(delta,
     1            nsrc,srcvals,srcpts,srcwts,sigs,sigd,nts,ts,
     2            tsid,dtab,nordd,nintd,smax,iker,slp,dlp,
     3            timeinfo,ier)
               if (ier.ne.0) goto 850
               deallocate(srcvals,srcpts,srcwts,sigs,sigd)
               ifsrcalloc = 0
 150           continue
            enddo
            t3t = drq_wtime()
            timeinfo(11) = timeinfo(11) + t3t-t2

c           (ii): the local regularized kernel at delta_klev at the
c           targets with kterm = klev
            do klev = kl,kmaxb
               delta = delta0/2.0d0**klev
               rcut = smax*delta
               ilevcur = ibaselev + max(0_8,klev-kl-isub)
               nts = 0
               do i = 1,ntb
                  if (tbk(i).eq.klev .and. tbz(i).lt.rcut) then
                     nts = nts + 1
                     ts(1,nts) = tb(1,i)
                     ts(2,nts) = tb(2,i)
                     ts(3,nts) = tb(3,i)
                     tsid(nts) = tbid(i)
                  endif
               enddo
               if (nts.le.0) goto 250
               call l3d_adap_count(isbox,pstart,pcnt,ipaddr,
     1            plist,ptptr,ptlist,kterm,zeta,ioff,klev,0_8,targs,
     1            tloc,
     2            ilevcur,rcut,npols,npts,ixyzs,srccoefs,ntree,trilev,
     3            polhit,polsrc,npolsq,nsrcmax,ier)
               if (ier.ne.0) goto 850
               if (nsrcmax.le.0) goto 250
               allocate(srcvals(12,nsrcmax),srcpts(3,nsrcmax))
               allocate(srcwts(nsrcmax),sigs(nsrcmax),sigd(nsrcmax))
               ifsrcalloc = 1
               nsrc = 0
               call l3d_adap_append(isbox,pstart,pcnt,ipaddr,
     1            plist,ptptr,ptlist,kterm,zeta,ioff,klev,0_8,targs,
     1            tloc,
     2            ilevcur,rcut,norder,npols,npts,ixyzs,srccoefs,
     3            sigcoef_s,sigcoef_d,ntree,trilev,vertsall,polhit,
     4            polsrc,areas(ilevcur+1),wts,npolsq,uvsq,wtsq,rat1,
     5            rat2,rsc1,nsrcmax,srcvals,srcpts,srcwts,sigs,
     6            sigd,nsrc,timeinfo,ier)
               if (ier.ne.0) goto 850
               if (nsrc.le.0) then
                  deallocate(srcvals,srcpts,srcwts,sigs,sigd)
                  ifsrcalloc = 0
                  goto 250
               endif
               if (ioff.eq.0) then
                  call l3d_loc_direct(delta,
     1               nsrc,srcvals,srcpts,srcwts,sigs,sigd,nts,ts,
     2               tsid,tab,nord,nint,smax,iker,slp,dlp,
     3               timeinfo,ier)
               else
                  call l3d_off_direct(
     1               delta,nsrc,srcvals,srcpts,srcwts,sigs,sigd,
     2               nts,ts,tsid,coefs,coefh,hsq,hsgn,wtab,nordw,
     3               nintw,wptab,iker,slp,dlp,timeinfo,ier)
               endif
               if (ier.ne.0) goto 850
               deallocate(srcvals,srcpts,srcwts,sigs,sigd)
               ifsrcalloc = 0
 250           continue
            enddo
 310        continue
         enddo
         deallocate(pstart,pcnt)
 320     continue
      enddo
      deallocate(mark,tb,tbid,tbk,tbz,ts,tsid,plist,pcl,pbox,ipaddr)
c     (iii): on a patch finer than kterm that meets the ball of radius
c     smax*delta_kterm about the target, the local regularized kernel at
c     delta_kterm minus the difference kernels at the levels
c     kterm,...,kpatch-1 (with the densities negated)
      do klev = 0,kmax-1
         delta = delta0/2.0d0**klev
         rcut = smax*delta
         nt3 = 0
         do it = 1,ntarg
            if (kterm(it).eq.klev .and. (ioff.eq.0 .or.
     1         abs(zeta(it)).lt.rcut)) nt3 = nt3 + 1
         enddo
         np3 = 0
         do ipatch = 1,npatches
            if (kpatch(ipatch).gt.klev) np3 = np3 + 1
         enddo
         if (nt3.eq.0 .or. np3.eq.0) goto 400
         allocate(t3(3,nt3),id3(nt3),cms3(3,np3),rad3(np3))
         allocate(map3(np3))
         j = 0
         do it = 1,ntarg
            if (kterm(it).eq.klev .and. (ioff.eq.0 .or.
     1         abs(zeta(it)).lt.rcut)) then
               j = j + 1
               t3(1,j) = targs(1,it)
               t3(2,j) = targs(2,it)
               t3(3,j) = targs(3,it)
               id3(j) = itargid(it)
            endif
         enddo
         j = 0
         do ipatch = 1,npatches
            if (kpatch(ipatch).gt.klev) then
               j = j + 1
               cms3(1,j) = cms(1,ipatch)
               cms3(2,j) = cms(2,ipatch)
               cms3(3,j) = cms(3,ipatch)
               rad3(j) = radnear(ipatch) + rcut
     1            - smax*delta0/2.0d0**kpatch(ipatch)
               map3(j) = ipatch
            endif
         enddo
         allocate(lz3(np3))
         do j = 1,np3
            lz3(j) = 0
         enddo
         call drq_near_list(np3,lz3,cms3,rad3,nt3,t3,nnz3,
     1      pp3,pl3,ier)
         deallocate(lz3)
         if (ier.ne.0) goto 850
         if (nnz3.le.0) then
            deallocate(pp3,pl3)
            goto 390
         endif
         allocate(tl3(3,nt3),tid3(nt3))
         do j = 1,np3
            ntl = pp3(j+1) - pp3(j)
            if (ntl.le.0) goto 380
            ipatch = map3(j)
            do jj = 1,ntl
               it = pl3(pp3(j)+jj-1)
               tl3(1,jj) = t3(1,it)
               tl3(2,jj) = t3(2,it)
               tl3(3,jj) = t3(3,it)
               tid3(jj) = id3(it)
            enddo
            call drq_src_count(ipatch,ibaselev,
     1         npols,npts,ixyzs,srccoefs,ntl,tl3,rcut,ntree,
     2         trilev,polhit,polsrc,nsrcadd,ier)
            if (ier.ne.0) goto 850
            if (npolsq.ne.npols) nsrcadd = (nsrcadd/npols)*npolsq
            if (nsrcadd.le.0) goto 380
            allocate(srcvals(12,nsrcadd),srcpts(3,nsrcadd))
            allocate(srcwts(nsrcadd),sigs(nsrcadd),sigd(nsrcadd))
            ifsrcalloc = 1
            nsrc = 0
            if (npolsq.eq.npols) then
               call drq_src_append(ipatch,ibaselev,
     1            npols,npts,ixyzs,srccoefs,sigcoef_s,
     2            sigcoef_d,ntl,tl3,rcut,ntree,trilev,
     3            polhit,polsrc,areas(ibaselev+1),wts,nsrcadd,
     4            srcvals,srcpts,srcwts,sigs,sigd,nsrc,
     5            timeinfo,ier)
            else
               call drq_src_append_q(ipatch,ibaselev,
     1            norder,npols,npts,ixyzs,srccoefs,sigcoef_s,
     2            sigcoef_d,ntl,tl3,rcut,ntree,trilev,vertsall,
     3            polhit,polsrc,areas(ibaselev+1),npolsq,uvsq,wtsq,
     4            rat1,rat2,rsc1,nsrcadd,srcvals,srcpts,srcwts,
     5            sigs,sigd,nsrc,timeinfo,ier)
            endif
            if (ier.ne.0) goto 850
            if (ioff.eq.0) then
               call l3d_loc_direct(delta,
     1            nsrc,srcvals,srcpts,srcwts,sigs,sigd,ntl,tl3,
     2            tid3,tab,nord,nint,smax,iker,slp,dlp,
     3            timeinfo,ier)
            else
               call l3d_off_direct(
     1            delta,nsrc,srcvals,srcpts,srcwts,sigs,sigd,ntl,
     2            tl3,tid3,coefs,coefh,hsq,hsgn,wtab,nordw,nintw,
     3            wptab,iker,slp,dlp,timeinfo,ier)
            endif
            if (ier.ne.0) goto 850
            do i = 1,nsrc
               sigs(i) = -sigs(i)
               sigd(i) = -sigd(i)
            enddo
            do l = klev,kpatch(ipatch)-1
               call l3d_loc_direct(
     1            delta0/2.0d0**l,nsrc,srcvals,srcpts,srcwts,
     2            sigs,sigd,ntl,tl3,tid3,dtab,nordd,nintd,smax,
     3            iker,slp,dlp,timeinfo,ier)
               if (ier.ne.0) goto 850
            enddo
            deallocate(srcvals,srcpts,srcwts,sigs,sigd)
            ifsrcalloc = 0
 380        continue
         enddo
         deallocate(pp3,pl3,tl3,tid3)
 390     continue
         deallocate(t3,id3,cms3,rad3,map3)
 400     continue
      enddo

      t1 = drq_wtime()
      timeinfo(9) = timeinfo(9) + t1-t0
      goto 900

 850  continue
      if (ifsrcalloc.eq.1) then
         deallocate(srcvals,srcpts,srcwts,sigs,sigd)
         ifsrcalloc = 0
      endif
 900  continue
      if (allocated(ptptr)) deallocate(ptptr)
      if (allocated(ptlist)) deallocate(ptlist)
      if (allocated(kterm)) deallocate(kterm)
      if (allocated(trilev)) deallocate(trilev,vertsall)
      if (allocated(areas)) deallocate(areas,uvs,wts,uvsq,wtsq)
      if (allocated(uvsd)) deallocate(uvsd,wtsd)
      if (allocated(rat1)) deallocate(rat1,rat2,rsc1)
      if (allocated(polhit)) deallocate(polhit,polsrc)
      if (allocated(coefs)) deallocate(coefs,coefh,hsq,hsgn,deltas)
      if (allocated(tloc)) deallocate(tloc)
      if (ifsrcalloc.eq.1) deallocate(srcvals,srcpts,srcwts,
     1   sigs,sigd)
      return
      end

c
c
c
      subroutine l3d_adap_count(isbox,pstart,pcnt,ipaddr,
     1   plist,ptptr,ptlist,kterm,zeta,ioff,klev,mode,targs,tloc,
     1   ilevcur,rcut,
     2   npols,npts,ixyzs,srccoefs,ntree,trilev,polhit,polsrc,npolsx,
     3   nsrcmax,ier)
c
c  This subroutine counts the active nodes of the patches in box isbox
c  of one level, each for its own targets that need the term at the
c  level klev (l3d_adap_targs): those with kterm > klev if mode = 1
c  (the difference kernels), and those with kterm = klev if mode = 0
c  (the local regularized kernels).  A patch has npolsx nodes on each
c  of its active subtriangles of the level ilevcur.
c
c  Input arguments:
c    - isbox: integer *8
c        the box
c    - pstart: integer *8 (*)
c        first position of each box in ipaddr (drq_patch_binsort)
c    - pcnt: integer *8 (*)
c        number of patches in each box
c    - ipaddr: integer *8 (*)
c        positions in plist of the patches, sorted by box
c    - plist: integer *8 (*)
c        the patches of the level
c    - ptptr: integer *8 (*)
c        the targets of patch j are ptlist(ptptr(j):ptptr(j+1)-1)
c    - ptlist: integer *8 (*)
c        target numbers
c    - kterm: integer *8 (*)
c        level of the cutoff of the local regularized kernel at each
c        target
c    - zeta: real *8 (*)
c        signed distance of each target from its closest surface point
c        (used if ioff = 1)
c    - ioff: integer *8
c        0 targets on the surface, 1 targets off the surface
c    - klev: integer *8
c        level of the term
c    - mode: integer *8
c        1 for the difference kernels, 0 for the local regularized
c        kernels
c    - targs: real *8 (3,*)
c        the targets
c    - ilevcur: integer *8
c        level of the subtriangles
c    - rcut: real *8
c        support radius of the term
c    - npols: integer *8
c        number of surface nodes on each patch
c    - npts: integer *8
c        number of surface nodes
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (*)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each
c        patch, (9,npts)
c    - ntree: integer *8
c        number of subtriangles (drq_tri_tree)
c    - trilev: integer *8 (*)
c        level of each subtriangle
c    - polhit: real *8 (*)
c        Koornwinder polynomials at the vertices and the centroid of
c        each subtriangle, (npols,4,ntree)
c    - polsrc: real *8 (*)
c        Koornwinder polynomials at the nodes of each subtriangle,
c        (npols,npols,ntree)
c    - npolsx: integer *8
c        number of nodes of the rule
c
c  Input/output arguments:
c    - tloc: real *8 (3,*)
c        work array for the targets of one patch
c
c  Output arguments:
c    - nsrcmax: integer *8
c        number of active nodes
c    - ier: integer *8
c        error code, 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 pstart(*),pcnt(*),ipaddr(*),plist(*),ptptr(*)
      integer *8 ptlist(*),kterm(*),ixyzs(*),trilev(*)
      real *8 targs(3,*),tloc(3,*),srccoefs(*),polhit(*),polsrc(*)
      real *8 zeta(*)

      ier = 0
      nsrcmax = 0
      do jp = 1,pcnt(isbox)
         ipatch = plist(ipaddr(pstart(isbox)+jp-1))
         call l3d_adap_targs(ipatch,ptptr,ptlist,kterm,
     1      zeta,ioff,klev,mode,rcut,targs,tloc,ntloc)
         if (ntloc.le.0) goto 100
         call drq_src_count(ipatch,ilevcur,npols,
     1      npts,ixyzs,srccoefs,ntloc,tloc,rcut,ntree,trilev,polhit,
     2      polsrc,nsrcadd,ier)
         if (ier.ne.0) return
         if (npolsx.ne.npols) nsrcadd = (nsrcadd/npols)*npolsx
         nsrcmax = nsrcmax + nsrcadd
 100     continue
      enddo
      return
      end

c
c
c
      subroutine l3d_adap_append(isbox,pstart,pcnt,ipaddr,
     1   plist,ptptr,ptlist,kterm,zeta,ioff,klev,mode,targs,tloc,
     1   ilevcur,rcut,
     2   norder,npols,npts,ixyzs,srccoefs,sigcoef_s,sigcoef_d,ntree,
     3   trilev,vertsall,polhit,polsrc,area,wts,npolsx,uvsx,wtsx,
     4   rat1,rat2,rsc1,nsrcmax,srcvals,srcpts,srcwts,sigs,sigd,
     5   nsrc,timeinfo,ier)
c
c  This subroutine appends the active nodes counted by l3d_adap_count
c  to the source arrays, after their first nsrc entries: on the surface
c  rule (drq_src_append) if npolsx = npols, and otherwise on the rule
c  with the npolsx nodes uvsx and the weights wtsx (drq_src_append_q).
c
c  Input arguments:
c    - isbox: integer *8
c        the box
c    - pstart: integer *8 (*)
c        first position of each box in ipaddr (drq_patch_binsort)
c    - pcnt: integer *8 (*)
c        number of patches in each box
c    - ipaddr: integer *8 (*)
c        positions in plist of the patches, sorted by box
c    - plist: integer *8 (*)
c        the patches of the level
c    - ptptr: integer *8 (*)
c        the targets of patch j are ptlist(ptptr(j):ptptr(j+1)-1)
c    - ptlist: integer *8 (*)
c        target numbers
c    - kterm: integer *8 (*)
c        level of the cutoff of the local regularized kernel at each
c        target
c    - zeta: real *8 (*)
c        signed distance of each target from its closest surface point
c        (used if ioff = 1)
c    - ioff: integer *8
c        0 targets on the surface, 1 targets off the surface
c    - klev: integer *8
c        level of the term
c    - mode: integer *8
c        1 for the difference kernels, 0 for the local regularized
c        kernels
c    - targs: real *8 (3,*)
c        the targets
c    - ilevcur: integer *8
c        level of the subtriangles
c    - rcut: real *8
c        support radius of the term
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npols: integer *8
c        number of surface nodes on each patch
c    - npts: integer *8
c        number of surface nodes
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (*)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each
c        patch, (9,npts)
c    - sigcoef_s: real *8 (*)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (*)
c        Koornwinder coefficients of the double layer density
c    - ntree: integer *8
c        number of subtriangles (drq_tri_tree)
c    - trilev: integer *8 (*)
c        level of each subtriangle
c    - vertsall: real *8 (*)
c        vertices of each subtriangle, (2,3,ntree)
c    - polhit: real *8 (*)
c        Koornwinder polynomials at the vertices and the centroid of
c        each subtriangle, (npols,4,ntree)
c    - polsrc: real *8 (*)
c        Koornwinder polynomials at the nodes of each subtriangle,
c        (npols,npols,ntree)
c    - area: real *8
c        area of a subtriangle of level ilevcur relative to the
c        standard simplex
c    - wts: real *8 (*)
c        weights of the surface rule on the standard simplex
c    - npolsx: integer *8
c        number of nodes of the rule
c    - uvsx: real *8 (*)
c        nodes of the rule on the standard simplex, (2,npolsx)
c    - wtsx: real *8 (*)
c        weights of the rule
c    - rat1: real *8 (*)
c        recurrence coefficients of the Koornwinder polynomials
c        (drq_koornf_init)
c    - rat2: real *8 (*)
c        recurrence coefficients of the Koornwinder polynomials
c    - rsc1: real *8 (*)
c        scaling factors of the Koornwinder polynomials
c    - nsrcmax: integer *8
c        size of the source arrays
c
c  Input/output arguments:
c    - tloc: real *8 (3,*)
c        work array for the targets of one patch
c    - srcvals: real *8 (12,*)
c        xyz, dxyz/du, dxyz/dv, and the unit normal at the nodes
c    - srcpts: real *8 (3,*)
c        the nodes
c    - srcwts: real *8 (*)
c        quadrature weights of the nodes
c    - sigs: real *8 (*)
c        single layer density at the nodes
c    - sigd: real *8 (*)
c        double layer density at the nodes
c    - nsrc: integer *8
c        number of nodes in the arrays, incremented
c    - timeinfo: real *8 (*)
c        timings and counts, incremented as in drq_src_append
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 12 if nsrcmax is too small
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 pstart(*),pcnt(*),ipaddr(*),plist(*),ptptr(*)
      integer *8 ptlist(*),kterm(*),ixyzs(*),trilev(*)
      real *8 targs(3,*),tloc(3,*),srccoefs(*),sigcoef_s(*)
      real *8 sigcoef_d(*),vertsall(*),polhit(*),polsrc(*),wts(*)
      real *8 uvsx(*),wtsx(*),rat1(*),rat2(*),rsc1(*)
      real *8 srcvals(12,*),srcpts(3,*),srcwts(*),sigs(*),sigd(*)
      real *8 timeinfo(*),zeta(*)

      ier = 0
      do jp = 1,pcnt(isbox)
         ipatch = plist(ipaddr(pstart(isbox)+jp-1))
         call l3d_adap_targs(ipatch,ptptr,ptlist,kterm,
     1      zeta,ioff,klev,mode,rcut,targs,tloc,ntloc)
         if (ntloc.le.0) goto 100
         if (npolsx.eq.npols) then
            call drq_src_append(ipatch,ilevcur,npols,
     1         npts,ixyzs,srccoefs,sigcoef_s,sigcoef_d,ntloc,tloc,
     2         rcut,ntree,trilev,polhit,polsrc,area,wts,nsrcmax,
     3         srcvals,srcpts,srcwts,sigs,sigd,nsrc,timeinfo,ier)
         else
            call drq_src_append_q(ipatch,ilevcur,
     1         norder,npols,npts,ixyzs,srccoefs,sigcoef_s,sigcoef_d,
     2         ntloc,tloc,rcut,ntree,trilev,vertsall,polhit,polsrc,
     3         area,npolsx,uvsx,wtsx,rat1,rat2,rsc1,nsrcmax,
     4         srcvals,srcpts,srcwts,sigs,sigd,nsrc,timeinfo,ier)
         endif
         if (ier.ne.0) return
 100     continue
      enddo
      return
      end

c
c
c
      subroutine l3d_adap_targs(ipatch,ptptr,ptlist,
     1   kterm,zeta,ioff,klev,mode,rcut,targs,tloc,ntloc)
c
c  This subroutine copies to tloc the targets of patch ipatch that need
c  the term at the level klev: those with kterm > klev if mode = 1, and
c  those with kterm = klev if mode = 0, the latter, off the surface
c  (ioff = 1), only if |zeta| < rcut.
c
c  Input arguments:
c    - ipatch: integer *8
c        the patch
c    - ptptr: integer *8 (*)
c        the targets of patch j are ptlist(ptptr(j):ptptr(j+1)-1)
c    - ptlist: integer *8 (*)
c        target numbers
c    - kterm: integer *8 (*)
c        level of the cutoff of the local regularized kernel at each
c        target
c    - zeta: real *8 (*)
c        signed distance of each target from its closest surface point
c        (used if ioff = 1)
c    - ioff: integer *8
c        0 targets on the surface, 1 targets off the surface
c    - klev: integer *8
c        level of the term
c    - mode: integer *8
c        1 for the difference kernels, 0 for the local regularized
c        kernels
c    - rcut: real *8
c        support radius of the term
c    - targs: real *8 (3,*)
c        the targets
c
c  Output arguments:
c    - tloc: real *8 (3,*)
c        the selected targets
c    - ntloc: integer *8
c        number of selected targets
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ptptr(*),ptlist(*),kterm(*)
      real *8 targs(3,*),tloc(3,*),zeta(*)

      ntloc = 0
      do jj = ptptr(ipatch),ptptr(ipatch+1)-1
         it = ptlist(jj)
         if (mode.eq.0 .and. ioff.eq.1) then
            if (abs(zeta(it)).ge.rcut) goto 100
         endif
         if ((mode.eq.1 .and. kterm(it).gt.klev) .or.
     1      (mode.eq.0 .and. kterm(it).eq.klev)) then
            ntloc = ntloc + 1
            tloc(1,ntloc) = targs(1,it)
            tloc(2,ntloc) = targs(2,it)
            tloc(3,ntloc) = targs(3,it)
         endif
 100     continue
      enddo
      return
      end

c
c
c
      subroutine drq_near_list(npatches,kpatch,cms,radnear,
     1   ntarg,targs,nnz,ptptr,ptlist,ier)
c
c  This subroutine builds the patch-to-target list in compressed row
c  form: the targets of patch j, ptlist(ptptr(j):ptptr(j+1)-1), are
c  those within radnear(j) of cms(:,j).  The list is built for the
c  patches of each level separately (drq_near_mem_cpp), among the
c  targets in the bounding box of their centers enlarged by their
c  largest radius, so that the targets are binned at the radius of the
c  patches of that level.  ptptr and ptlist are allocated here, and a
c  caller needs an explicit interface.
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - kpatch: integer *8 (npatches)
c        level of each patch
c    - cms: real *8 (3,npatches)
c        patch centers
c    - radnear: real *8 (npatches)
c        radius about the center of each patch that holds its targets
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c
c  Output arguments:
c    - nnz: integer *8
c        number of patch-target pairs
c    - ptptr: integer *8, allocatable (:)
c        allocated with npatches+1 entries: the targets of patch j are
c        ptlist(ptptr(j):ptptr(j+1)-1)
c    - ptlist: integer *8, allocatable (:)
c        allocated with max(1,nnz) entries: target numbers
c    - ier: integer *8
c        error code: 0 on success, otherwise that of drq_near_mem_cpp
c        or drq_near_copy_cpp
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      interface
         subroutine drq_grow(a,n,m)
         integer *8 n,m
         integer *8, allocatable :: a(:)
         end subroutine
      end interface
      integer *8 npatches,ntarg,nnz,ier,kpatch(npatches)
      real *8 cms(3,npatches),radnear(npatches),targs(3,ntarg)
      integer *8, allocatable :: ptptr(:),ptlist(:)
      integer *8, allocatable :: lp(:),cnt(:),pp(:),pl(:)
      integer *8, allocatable :: plall(:),offs(:)
      real *8, allocatable :: cl(:,:),rl(:),ts(:,:)
      integer *8, allocatable :: idx(:)
      real *8 bl(3),bh(3)

      ier = 0
      kmax = 0
      do j = 1,npatches
         kmax = max(kmax,kpatch(j))
      enddo
      allocate(lp(npatches),cnt(npatches),cl(3,npatches))
      allocate(rl(npatches),offs(npatches))
      allocate(ts(3,ntarg),idx(ntarg))
      do j = 1,npatches
         cnt(j) = 0
      enddo
c     the lists of the levels are appended to plall; cnt and offs
c     locate the list of each patch in it
      nnz = 0
      allocate(plall(1))
      nall = 0
      do kl = 0,kmax
         nl = 0
         do j = 1,npatches
            if (kpatch(j).eq.kl) then
               nl = nl + 1
               lp(nl) = j
               cl(1,nl) = cms(1,j)
               cl(2,nl) = cms(2,j)
               cl(3,nl) = cms(3,j)
               rl(nl) = radnear(j)
            endif
         enddo
         if (nl.eq.0) goto 100
c        the targets in the bounding box of the patch centers of this
c        level, enlarged by the largest radius
         rmx = 0
         do m = 1,3
            bl(m) = cl(m,1)
            bh(m) = cl(m,1)
         enddo
         do i = 1,nl
            rmx = max(rmx,rl(i))
            do m = 1,3
               bl(m) = min(bl(m),cl(m,i))
               bh(m) = max(bh(m),cl(m,i))
            enddo
         enddo
         nts = 0
         do it = 1,ntarg
            if (targs(1,it).ge.bl(1)-rmx .and.
     1         targs(1,it).le.bh(1)+rmx .and.
     2         targs(2,it).ge.bl(2)-rmx .and.
     3         targs(2,it).le.bh(2)+rmx .and.
     4         targs(3,it).ge.bl(3)-rmx .and.
     5         targs(3,it).le.bh(3)+rmx) then
               nts = nts + 1
               idx(nts) = it
               ts(1,nts) = targs(1,it)
               ts(2,nts) = targs(2,it)
               ts(3,nts) = targs(3,it)
            endif
         enddo
         if (nts.eq.0) goto 100
         call drq_near_mem_cpp(cl,nl,rl,ts,nts,
     1      nnzl,ier)
         if (ier.ne.0) return
         allocate(pp(nl+1),pl(max(1_8,nnzl)))
         call drq_near_copy_cpp(nl,nnzl,pp,pl,ier)
         if (ier.ne.0) return
         do i = 1,nnzl
            pl(i) = idx(pl(i))
         enddo
         if (nnzl.gt.0) then
            call drq_grow(plall,nall,nall+nnzl)
            do i = 1,nl
               j = lp(i)
               cnt(j) = pp(i+1) - pp(i)
               offs(j) = nall + pp(i) - 1
            enddo
            do i = 1,nnzl
               plall(nall+i) = pl(i)
            enddo
            nall = nall + nnzl
         endif
         deallocate(pp,pl)
 100     continue
      enddo
      nnz = nall
      allocate(ptptr(npatches+1),ptlist(max(1_8,nnz)))
      ptptr(1) = 1
      do j = 1,npatches
         ptptr(j+1) = ptptr(j) + cnt(j)
         do i = 1,cnt(j)
            ptlist(ptptr(j)+i-1) = plall(offs(j)+i)
         enddo
      enddo
      deallocate(lp,cnt,cl,rl,offs,plall,ts,idx)
      return
      end

c
c
c
      subroutine drq_grow(a,n,m)
c
c  This subroutine enlarges the allocatable integer array a, if it has
c  fewer than m entries, to max(m,2*size(a)) entries; its first n
c  entries are kept.
c
c  Input arguments:
c    - n: integer *8
c        number of entries to keep, at most size(a)
c    - m: integer *8
c        number of entries needed
c
c  Input/output arguments:
c    - a: integer *8, allocatable (:)
c        allocated on input; on output it has at least m entries, and
c        its first n entries are those of the input
c
      implicit integer *8 (i-n)
      integer *8, allocatable :: a(:),b(:)
      if (size(a).ge.m) return
      allocate(b(max(m,2*size(a))))
      do i = 1,n
         b(i) = a(i)
      enddo
      call move_alloc(b,a)
      return
      end
