C     SPDX-License-Identifier: GPL-3.0-or-later
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C+    Johnson-Cook plasticity and progressive damage                   +
C+    VUMAT for coupled plane-strain analysis in Abaqus/Explicit       +
C+                                                                     +
C+    Author      : Feng Pan, Alexander Hartmaier                      +
C+    Affiliation : ICAMS, Ruhr-Universität Bochum                     +
C+    Contact     : feng.pan@rub.de, alexander.hartmaier@rub.de        +
C+    Interface   : Abaqus/Explicit 2022; fixed-form Fortran           +
C+    State format: 70409                                              +
C+    Documented  : 2026-11-27                                         +
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C=======================================================================
C     GENERAL MODEL INFORMATION
C=======================================================================
C     Isotropic elasticity, J2 plasticity with Johnson-Cook hardening,
C     rate dependence and thermal softening, and JC damage initiation.
C     Damage options: off, linear displacement, or incremental energy.
C     The stress update supports Green-Naghdi and Jaumann rates.
C
C     Use for 2D plane strain only: ndir=3, nshr=1, F33=1. Stress/strain
C     order: 11, 22, 33, 12; shear strain is tensor shear. Endpoint and
C     intermediate volume mappings must have positive J. Start a new
C     analysis stress-free at J=1 with zero material history. The
C     routine initializes the active flag; arbitrary initial stress and
C     migration from other state formats are not supported. Temperatures
C     must be in kelvin and satisfy 0 < T < Tm. No plane stress, 3D,
C     melting, annealing or exponential softening. Mechanical properties
C     are constants per material, not field tables. Restart requires the
C     same 220-SDV format and matching stress-rate and thermal protocol
C     settings. State markers must not be edited.
C=======================================================================
C     ABAQUS SETUP AND USE
C=======================================================================
C     1. Use a compatible Abaqus/Fortran compiler and Explicit double
C        precision for analysis and packager (double=both).
C     2. Select this entire file as the job's user subroutine. It
C        contains VUMAT and the required VEXTERNALDB lifecycle callback.
C        If another VEXTERNALDB is used, combine the callbacks before
C        use.
C     3. For self-heating use coupled temperature-displacement
C        plane-strain elements (e.g. CPE4RT) and Dynamic, Temp-disp,
C        Explicit.
C     4. Define User Material, Mechanical, with 26 constants in the
C        order below. Allocate exactly 220 SDVs and set deletion
C        variable to 41. Enable element deletion in the section
C        controls.
C     5. Replace built-in Elastic, Plastic, Rate Dependent, Damage
C        Initiation and Damage Evolution with this user material. Retain
C        Density, Conductivity, Specific Heat, Expansion and Inelastic
C        Heat Fraction as appropriate for the coupled model.
C     6. Set Abaqus Density and PROPS(25) to the same physical, unscaled
C        initial density. Do not multiply PROPS(25) by mass scaling.
C     7. Leave EFFMOD disabled for this setup. Optional effective-modulus
C        output remains implemented in the routine.
C     8. Set geometry, contact, frictional heating, thermal boundaries,
C        initial temperature, time increments and outputs in Abaqus.
C        This routine does not prescribe these model settings.
C
C     Abaqus supplies temperature and mechanical strain increments. Only
C     degraded plastic work is returned as inelastic energy; Abaqus
C     applies Inelastic Heat Fraction once to generate heat.
C     Damage-release energy is recorded separately and is not a heat
C     source. PROPS(19) does not set the heat fraction. Without a
C     thermal temperature solution, this routine does not integrate
C     self-heating. Large increments can fail the tangent or dissipation
C     checks; time-step refinement is required for under-resolved
C     loading.
C=======================================================================
C     USER MATERIAL CONSTANTS: PROPS(1:26)
C=======================================================================
C     Use a consistent unit system. The example below uses
C     N-mm-s-tonne-K: stress in MPa, displacement in mm, Gf in N/mm,
C     density in tonne/mm^3 and strain rates in 1/s.
C
C       1  E       Young's modulus; E > 0.
C       2  nu      Poisson's ratio; -1 < nu < 0.5.
C       3  A       JC initial strength; A > 0.
C       4  B       JC hardening coefficient; B >= 0.
C       5  n       JC hardening exponent; 0 < n <= 1.
C       6  C       JC flow-rate coefficient; C >= 0.
C       7  r0flow  Reference plastic strain rate for flow; > 0.
C       8  m       JC thermal-softening exponent; m > 0.
C       9  Tm      Melting temperature; Tm > Tref.
C      10  Tref    Reference/transition temperature; Tref > 0.
C      11  D1      JC damage initiation constant.
C      12  D2      JC damage initiation constant.
C      13  D3      Triaxiality factor uses D1+D2*exp(-D3*eta).
C      14  D4      Damage rate coefficient; uses raw dp/dt.
C      15  D5      Damage temperature coefficient.
C      16  r0dmg   Damage reference rate; > 0, independent of item 7.
C      17  mode    0: damage off; 1: displacement; 2: energy.
C      18  value   0 if mode=0; uf > 0 if mode=1; Gf > 0 if mode=2.
C      19  unused  Compatibility slot; set 0.
C      20  filter  2: time-constant filter; 3: fixed-weight filter.
C      21  w       Current-rate weight in mode 3; 0 < w <= 1. Suggested 0.9.
C                  Checked but unused in mode 2; use 1 there.
C      22  mu      Time constant in mode 2; mu >= 0, in time units.
C                  Must be 0 in mode 3.
C      23  unused  Compatibility flag; accepts 0/1, use 0.
C      24  unused  Compatibility flag; accepts 0/1, use 0.
C      25  rho0    Initial physical density; rho0 > 0.
C      26  rate    0: Green-Naghdi; 1: Jaumann. Suggeted 1.
C
C     The interface also accepts 25 constants, defaulting to
C     Green-Naghdi. The rate filter is rnew=(1-w)*rold+w*dp/dt. Mode 2
C     uses w=dt/(mu+dt); mode 3 uses item 21. This changes material
C     response. Damage D4 always uses the unfiltered rate dp/dt. The
C     three damage factors (triaxiality, rate and temperature) must each
C     be positive and finite along the actual material path. Energy-mode
C     driving strength must also remain positive and finite.
C-----------------------------------------------------------------------
C     EXAMPLE MATERIAL CARD (MECHANICAL PART)
C-----------------------------------------------------------------------
C     *Density
C     2.8e-9,
C     *Depvar, delete=41
C     220,
C     *User Material, constants=26
C     71000., 0.33, 527., 114., 0.75, 0.0083, 1., 0.859
C     973.15, 298.15, 0.13, 0.13, 1.5, 0.011, 1.099, 1.
C     2., 11.3, 0., 3., 0.9, 0., 0., 0.
C     2.8e-9, 1.
C
C     For another region, assign a separate material/section and change
C     item 18 to its Gf (energy mode) or uf (displacement mode). Use
C     User Material constants, not a built-in Damage Evolution card.
C=======================================================================
C     STATE VARIABLES AND OUTPUT: ESSENTIAL REFERENCE
C=======================================================================
C     Allocate all 220 SDVs even when requesting only selected outputs.
C     Plastic strain and damage are available as SDVs, not native PEEQ
C     or SDEG for this user material. Request S, TEMP/NT and STATUS too.
C
C       7       Accumulated equivalent plastic strain p.
C       9       Actual plastic strain increment, truncated at deletion.
C      16       Full-prediction raw plastic rate dp/dt.
C      20       Temperature supplied for the material update.
C      25,29    Damage initiation index omega and permanent onset flag.
C      36,37    Damage D (0 to 1) and post-onset plastic displacement u.
C      38,39    Onset Mises stress and uf diagnostic. In energy mode,
C               SDV39=2*Gf/onset stress is an onset diagnostic,
C               not a fixed deletion distance.
C      40       Initial characteristic length L0 used in evolution.
C      41,42    Active flag (1 alive, 0 deleted) and initialized flag.
C      47       Current energy-evolution driving strength.
C      57,68    Stored filtered plastic rate and total volume ratio J.
C      136      Signed accumulated ledger U = W - P - Qdamage.
C      137,138  Accumulated plastic work P and mechanical work W.
C      139,140  Accumulated and incremental local balance residuals.
C      160      State-format marker 70409.
C      161:164  Stored effective Kirchhoff stress, tau = J*sigma_eff.
C      181,182  Within-increment onset/deletion positions; -1 if absent.
C      183      Active increment fraction; 1 if the point survives.
C      187,188  New/old instantaneous spring norms in damage modes;
C               new/old signed ledgers when damage is disabled.
C      189,190  Incremental and accumulated damage-release energy.
C               SDV49 duplicates the accumulated damage release.
C      193,194  Actual mechanical/plastic work increments.
C      201      Stress-rate mode: 0 Green-Naghdi, 1 Jaumann.
C      208,209  Energy-mode slope dD/du and proposed full damage growth.
C      210,220  Stress-rate and thermal state-protocol markers.
C      211:214  Mechanical volume strain new/old, its increment, ln(J).
C
C     W, P and Qdamage above are per reference volume; VUMAT returns
C     specific energies per mass through enerInternNew/enerInelasNew.
C     SDV136 is a signed work ledger, not a nonnegative elastic
C     potential. Native ALLDMD alone does not report this VUMAT's damage
C     dissipation. For integrated SDV energy, use initial
C     integration-point volumes and retain the final cumulative values
C     of deleted material points.
C=======================================================================
C     ALGORITHM AND SOURCE ORGANIZATION
C=======================================================================
C     VUMAT validates inputs, handles probes/deleted points, updates
C     effective stress, evolves damage, then writes stress and energies.
C     VEXTERNALDB supplies physical-increment context; persistent
C     material history is stored in SDVs rather than shared SAVE data.
C
C     JC strength uses H=A+B*p^n, S=1-Tstar^m and
C     R=1+C*log(max(1,r/r0flow)). Tstar is zero at or below Tref and
C     (T-Tref)/(Tm-Tref) above it. C=0 uses endpoint bisection; C>0 uses
C     old-state strain/rate tangents evaluated at current T. Damage
C     initiation uses effective triaxiality, raw rate and Tstar. After
C     onset, du=L0*dp on the active part of the increment. Energy mode
C     uses dD=Ydrv*du/(2*Gf), with Ydrv=Yold-Hrate*w*rold. D and u are
C     independent histories. 
C=======================================================================
C     VUMAT: SOLVER INTERFACE AND MATERIAL-POINT UPDATE
C=======================================================================
      subroutine vumat(
     1 nblock,ndir,nshr,nstatev,nfieldv,nprops,jInfoArray,
     2 stepTime,totalTime,dtArray,cmname,coordMp,charLength,
     3 props,density,strainInc,relSpinInc,
     4 tempOld,stretchOld,defgradOld,fieldOld,
     5 stressOld,stateOld,enerInternOld,enerInelasOld,
     6 tempNew,stretchNew,defgradNew,fieldNew,
     7 stressNew,stateNew,enerInternNew,enerInelasNew)
C-----------------------------------------------------------------------
C     Interface arrays and local workspaces
C-----------------------------------------------------------------------
C     so/sn: effective Kirchhoff stress; de: mechanical strain
C     increment. v: undamaged update results; z: damage, event and work
C     results. gd: objective-rate diagnostics; ic/rc: solver increment
C     context.
      include 'vaba_param.inc'
      character*80 cmname
      integer nblock,ndir,nshr,nstatev,nfieldv,nprops
      integer jInfoArray(*),k,j,ierr,ic(4),imode
      dimension props(nprops),density(nblock),coordMp(nblock,*)
      dimension charLength(nblock),dtArray(2*nblock+1)
      dimension strainInc(nblock,ndir+nshr)
      dimension relSpinInc(nblock,nshr),tempOld(nblock)
      dimension stretchOld(nblock,ndir+nshr)
      dimension defgradOld(nblock,ndir+2*nshr)
      dimension fieldOld(nblock,nfieldv)
      dimension stressOld(nblock,ndir+nshr)
      dimension stateOld(nblock,nstatev)
      dimension enerInternOld(nblock),enerInelasOld(nblock)
      dimension tempNew(nblock),stretchNew(nblock,ndir+nshr)
      dimension defgradNew(nblock,ndir+2*nshr)
      dimension fieldNew(nblock,nfieldv),stressNew(nblock,ndir+nshr)
      dimension stateNew(nblock,nstatev),enerInternNew(nblock)
      dimension enerInelasNew(nblock)
      double precision so(4),sn(4),de(4),v(40),fo(5),fn(5)
      double precision jo,jn,jmid,dt,tt,gg,bulk,snorm,ge,ke
      double precision r0,l0,s7v_det,s7v_norm,s7v_psi
      double precision jp,psip,ds(4),bridge,rc(3),tr,lam
      double precision hmold,hmnew,dhm,mcheck
      double precision z(24),sb(4),bf,dold,qb,mb
      double precision aspin,gd(10)
      logical first,s7v_finite
C-----------------------------------------------------------------------
C     Validate dimensions, properties and supported material modes
C-----------------------------------------------------------------------
      if (ndir.ne.3.or.nshr.ne.1.or.
     1    (nprops.ne.25.and.nprops.ne.26).or.
     2    nstatev.ne.220) then
         write(6,*) 'S7T: plane strain;25/26 props;220 SDVs.'
         call xplb_exit
         return
      end if
      imode=0
      if (nprops.eq.26) then
         if (.not.s7v_finite(props(26)).or.
     1       (props(26).ne.0.d0.and.props(26).ne.1.d0)) then
            write(6,*) 'S7J: prop26 must be 0 GN or 1 Jaumann.'
            call xplb_exit
            return
         end if
         imode=nint(props(26))
      end if
      call s7p_parameters(props,ierr)
      if (ierr.ne.0.or..not.s7v_finite(props(25)).or.
     1    props(25).le.0.d0) then
         write(6,*) 'S7V: invalid material/rho0.',ierr
         call xplb_exit
         return
      end if
      if ((props(17).ne.0.d0.and.props(17).ne.1.d0.and.
     1     props(17).ne.2.d0).or.jInfoArray(1).ne.0) then
         write(6,*) 'S7V: damage mode 0/1/2; no anneal.'
         call xplb_exit
         return
      end if
      if ((props(17).ne.0.d0.and.props(18).le.0.d0).or.
     1    (props(17).eq.0.d0.and.props(18).ne.0.d0)) then
         write(6,*) 'S7D: invalid displacement/energy evolution value.'
         call xplb_exit
         return
      end if
      do j=23,24
         if (props(j).ne.0.d0.and.props(j).ne.1.d0) then
            write(6,*) 'S7V: legacy flags must be 0 or 1.'
            call xplb_exit
            return
         end if
      end do
      r0=props(25)
      gg=props(1)/(2.d0*(1.d0+props(2)))
      bulk=props(1)/(3.d0*(1.d0-2.d0*props(2)))
C-----------------------------------------------------------------------
C     Identify physical increments and zero-time elastic probes
C-----------------------------------------------------------------------
      dt=dtArray(1)
      call s7l_context(0,ic,rc)
      if (ic(1).ne.1) then
c        Outside a physical increment: only zero-time probing is
c        supported. Keep virtual strains out of material history.
         if (stepTime.ne.0.d0.or.totalTime.ne.0.d0) then
            write(6,*) 'S7L: missing physical increment context.'
            write(6,*) 'S7L: include VEXTERNALDB from this file.'
            call xplb_exit
            return
         end if
         call s7l_note_probe
         lam=bulk-2.d0*gg/3.d0
         do k=1,nblock
            tr=strainInc(k,1)+strainInc(k,2)+strainInc(k,3)
            do j=1,4
               stressNew(k,j)=stressOld(k,j)+
     1                        2.d0*gg*strainInc(k,j)
               if (j.le.3) stressNew(k,j)=stressNew(k,j)+lam*tr
            end do
            do j=1,nstatev
               stateNew(k,j)=stateOld(k,j)
            end do
c           A probe may never stress or reactivate a dead point.
            if (stateOld(k,42).gt.0.5d0.and.
     1          stateOld(k,41).eq.0.d0) then
               do j=1,4
                  stressNew(k,j)=0.d0
               end do
            end if
c           Only a pristine point may receive the alive marker.
            if (stateOld(k,42).eq.0.d0.and.
     1          stateOld(k,160).eq.0.d0) stateNew(k,41)=1.d0
            enerInternNew(k)=enerInternOld(k)
            enerInelasNew(k)=enerInelasOld(k)
            if (jInfoArray(5).eq.1) then
               dtArray(1+k)=gg
               dtArray(1+nblock+k)=bulk
            end if
         end do
         return
      end if
C-----------------------------------------------------------------------
C     Validate the physical increment and callback time data
C-----------------------------------------------------------------------
c     Real first load, later step and restart all use full physics.
      first=.false.
      if (.not.s7v_finite(dt).or.dt.le.0.d0.or.
     1    ic(2).le.0.or.ic(3).le.0.or.
     2    .not.s7v_finite(rc(3)).or.rc(3).le.0.d0) then
         write(6,*) 'S7L: invalid physical increment context.'
         call xplb_exit
         return
      end if
      if (dabs(dt-rc(3)).gt.64.d0*epsilon(dt)*
     1    dmax1(dt,rc(3))) then
         write(6,*) 'S7L: material/context dt differ.',dt,rc(3)
         call xplb_exit
         return
      end if
C-----------------------------------------------------------------------
C     Material-point loop: copy and validate persistent history
C-----------------------------------------------------------------------
      do k=1,nblock
         do j=1,nstatev
            if (.not.s7v_finite(stateOld(k,j))) then
               write(6,*) 'S7D: nonfinite old SDV.',j
               call xplb_exit
               return
            end if
            stateNew(k,j)=stateOld(k,j)
         end do
         if (stateOld(k,42).gt.0.5d0.and.
     1       stateOld(k,160).ne.70409.d0) then
            write(6,*) 'S7D: incompatible state version.'
            call xplb_exit
            return
         end if
         if (stateOld(k,42).gt.0.5d0) then
            if (stateOld(k,201).ne.dble(imode).or.
     1          stateOld(k,210).ne.1.d0.or.
     2          stateOld(k,220).ne.1.d0) then
               write(6,*) 'S7T: objective/thermal protocol changed.'
               call xplb_exit
               return
            end if
         end if
C-----------------------------------------------------------------------
C     Deleted points: zero stress and freeze cumulative history
C-----------------------------------------------------------------------
c        Abaqus may pass zero kinematics to deleted points.
c        Freeze material history/energy before reading those inputs.
         if (stateOld(k,42).gt.0.5d0.and.
     1       stateOld(k,41).eq.0.d0) then
            if (stateOld(k,36).ne.1.d0) then
               write(6,*) 'S7D: dead point without D=1.'
               call xplb_exit
               return
            end if
            do j=1,4
               stressNew(k,j)=0.d0
               stateNew(k,42+j)=0.d0
            end do
            enerInternNew(k)=enerInternOld(k)
            enerInelasNew(k)=enerInelasOld(k)
            stateNew(k,9)=0.d0
            stateNew(k,16)=0.d0
            stateNew(k,19)=dt
            stateNew(k,28)=0.d0
            stateNew(k,52)=0.d0
            stateNew(k,53)=0.d0
            stateNew(k,54)=totalTime
            stateNew(k,104)=dt
            stateNew(k,105)=stepTime
            stateNew(k,106)=totalTime
            stateNew(k,111)=enerInternOld(k)
            stateNew(k,112)=enerInelasOld(k)
            stateNew(k,113)=enerInternNew(k)
            stateNew(k,114)=enerInelasNew(k)
            stateNew(k,115)=stateOld(k,42)
            stateNew(k,116)=stateOld(k,41)
            stateNew(k,117)=stateOld(k,36)
            stateNew(k,118)=stateOld(k,25)
            stateNew(k,140)=0.d0
            stateNew(k,144)=gg
            stateNew(k,145)=bulk
            do j=146,149
               stateNew(k,j)=0.d0
            end do
            stateNew(k,154)=0.d0
            stateNew(k,155)=0.d0
            stateNew(k,169)=stateOld(k,136)
            stateNew(k,173)=stateOld(k,173)+1.d0
            stateNew(k,174)=dble(ic(2))
            stateNew(k,175)=dble(ic(3))
            stateNew(k,177)=rc(1)
            stateNew(k,178)=rc(2)
            stateNew(k,179)=rc(3)
            stateNew(k,181)=-1.d0
            stateNew(k,182)=-1.d0
            do j=183,186
               stateNew(k,j)=0.d0
            end do
            stateNew(k,189)=0.d0
            stateNew(k,188)=stateOld(k,187)
            do j=191,197
               stateNew(k,j)=0.d0
            end do
            stateNew(k,200)=0.d0
            stateNew(k,47)=0.d0
            stateNew(k,208)=0.d0
            stateNew(k,209)=0.d0
            stateNew(k,215)=0.d0
            stateNew(k,216)=0.d0
            stateNew(k,219)=0.d0
            if (jInfoArray(5).eq.1) then
               dtArray(1+k)=gg
               dtArray(1+nblock+k)=bulk
            end if
            cycle
         end if
C-----------------------------------------------------------------------
C     Live points: validate energies, history, motion and temperature
C-----------------------------------------------------------------------
         if (.not.s7v_finite(density(k)).or.density(k).le.0.d0
     1       .or..not.s7v_finite(charLength(k)).or.
     2       charLength(k).le.0.d0.or.
     3       .not.s7v_finite(enerInternOld(k)).or.
     4       .not.s7v_finite(enerInelasOld(k))) then
            write(6,*) 'S7D: invalid density,length,old energy.'
            call xplb_exit
            return
         end if
         dold=stateOld(k,36)
         if (dold.lt.0.d0.or.dold.ge.1.d0.or.
     1       stateOld(k,25).lt.0.d0.or.stateOld(k,25).gt.1.d0
     2       .or.stateOld(k,7).lt.0.d0.or.
     3       stateOld(k,57).lt.0.d0.or.
     4       (stateOld(k,42).gt.0.5d0.and.
     5       (stateOld(k,41).ne.1.d0.or.
     6        stateOld(k,68).le.0.d0))) then
            write(6,*) 'S7D: corrupt live history.'
            call xplb_exit
            return
         end if
         jo=1.d0
         jn=1.d0
         jmid=1.d0
         tt=props(10)
         if (.not.first) then
            do j=1,5
               fo(j)=defgradOld(k,j)
               fn(j)=defgradNew(k,j)
               if (.not.s7v_finite(fo(j)).or.
     1             .not.s7v_finite(fn(j))) then
                  write(6,*) 'S7V: nonfinite F.'
                  call xplb_exit
                  return
               end if
            end do
            jo=s7v_det(fo)
            jn=s7v_det(fn)
            do j=1,5
               fo(j)=0.5d0*(fo(j)+fn(j))
            end do
            jmid=s7v_det(fo)
            if (.not.s7v_finite(jo).or.
     1          .not.s7v_finite(jn).or.jo.le.0.d0.or.
     2          jn.le.0.d0.or.jmid.le.0.d0.or.
     3          dabs(defgradOld(k,3)-1.d0).gt.1.d-8.or.
     4          dabs(defgradNew(k,3)-1.d0).gt.1.d-8) then
               write(6,*) 'S7V: positive J and F33=1 needed.'
               call xplb_exit
               return
            end if
            tt=tempNew(k)
            if (.not.s7v_finite(tt).or.tt.le.0.d0.or.
     1          tt.ge.props(9).or.
     2          .not.s7v_finite(tempOld(k)).or.
     3          tempOld(k).le.0.d0.or.tempOld(k).ge.props(9)) then
               write(6,*) 'S7L: solid-only requires 0<T<Tm.'
               write(6,*) 'S7L: point,Told,Tnew,Tm=',k,
     1                    tempOld(k),tt,props(9)
               call xplb_exit
               return
            end if
         end if
C-----------------------------------------------------------------------
C     Recover effective stress from persistent material history
C-----------------------------------------------------------------------
         bridge=0.d0
         jp=jo
         if (stateOld(k,42).gt.0.5d0) then
            bridge=1.d0
            jp=stateOld(k,68)
         end if
         do j=1,4
            de(j)=strainInc(k,j)
c           State components live in the same corotating basis.
c           Keep prior endpoint tau here; spin split uses a copy.
            if (bridge.eq.1.d0) then
               so(j)=stateOld(k,160+j)
            else
c              Bootstrap once for an uninitialized material point.
               so(j)=jo*stressOld(k,j)
            end if
            if (.not.s7v_finite(de(j)).or.
     1          .not.s7v_finite(so(j)).or.
     2          .not.s7v_finite(stressOld(k,j))) then
               write(6,*) 'S7V: invalid old stress/de.'
               call xplb_exit
               return
            end if
            ds(j)=stressOld(k,j)-(1.d0-dold)*so(j)/jp
         end do
C-----------------------------------------------------------------------
C     Update mechanical volume strain separately from total J
C-----------------------------------------------------------------------
c        Mechanical volume is an independent restartable history.
c        Do not infer it from total F, which includes thermal strain.
         hmold=0.d0
         if (bridge.eq.1.d0) hmold=stateOld(k,211)
         dhm=de(1)+de(2)+de(3)
         hmnew=hmold+dhm
         if (.not.s7v_finite(dhm).or.
     1       .not.s7v_finite(hmnew)) then
            write(6,*) 'S7T: nonrepresentable mechanical volume.'
            call xplb_exit
            return
         end if
         if (bridge.eq.0.d0) then
            if (dabs(dlog(jp)).gt.1.d-8.or.
     1          s7v_norm(so).gt.1.d-10*bulk) then
               write(6,*) 'S7A: start stress-free with J=1.'
               call xplb_exit
               return
            end if
         end if
         mcheck=(so(1)+so(2)+so(3))/3.d0
     1          -jp*bulk*hmold
         if (.not.s7v_finite(mcheck).or.
     1       dabs(mcheck).gt.1.d-10*dmax1(bulk,
     2       s7v_norm(so))) then
            write(6,*) 'S7A: inconsistent saved spherical stress.'
            call xplb_exit
            return
         end if
C-----------------------------------------------------------------------
C     Select the objective stress-rate update
C-----------------------------------------------------------------------
c        Accumulated signed elastic work is an independent state.
c        Never reconstruct it from an instantaneous stress norm.
         psip=0.d0
         if (bridge.eq.1.d0) psip=stateOld(k,136)
         aspin=relSpinInc(k,1)
         if (.not.s7v_finite(aspin)) then
            write(6,*) 'S7J: nonfinite relative spin increment.'
            call xplb_exit
            return
         end if
         do j=1,10
            gd(j)=0.d0
         end do
         gd(1)=dble(imode)
         gd(2)=aspin
         gd(10)=1.d0
         if (imode.eq.0) then
c           GN: same Cauchy core, mechanical-volume work wrapper.
            call s7c_update(props,so,stateOld(k,7),
     1           stateOld(k,57),stateOld(k,25),de,dt,tt,jp,jn,
     2           psip,hmold,first,sn,v,ierr)
         else
            call s7j_update(props,so,stateOld(k,7),
     1           stateOld(k,57),stateOld(k,25),de,dt,tt,jp,jn,
     2           psip,hmold,aspin,first,sn,v,gd,ierr)
         end if
         if (ierr.ne.0) then
            write(6,*) 'S7V: update failed point,code=',k,ierr
            if (ierr.eq.6) write(6,*)
     1         'Negative discrete dissipation: refine increment.'
            if (ierr.eq.30) write(6,*)
     1         'S7E: invalid tangent update; no silent clipping.'
            if (ierr.eq.9) write(6,*)
     1         'S7L: solid factor/strength not representable.'
            call xplb_exit
            return
         end if
C-----------------------------------------------------------------------
C     Evolve damage and locate onset/deletion inside the increment
C-----------------------------------------------------------------------
c        s7c_update already returned tau and consistent signed work.
         l0=charLength(k)
         if (stateOld(k,42).gt.0.5d0) l0=stateOld(k,40)
         call s7d_evolve(props,so,sn,de,v,stateOld(k,7),
     1        stateOld(k,25),dold,stateOld(k,37),stateOld(k,38),
     2        stateOld(k,39),l0,stateOld(k,29),jp,jn,hmold,
     3        aspin,imode,z,ierr)
         if (ierr.ne.0) then
            write(6,*) 'S7D: evolution failed point,code=',k,ierr
            call xplb_exit
            return
         end if
C-----------------------------------------------------------------------
C     Commit actual stress and strain/damage histories
C-----------------------------------------------------------------------
C     bf is the active increment fraction; returned stress is
C     (1-D)*tau/J. Deletion is linked to SDV41.
         bf=z(8)
         do j=1,4
            sb(j)=so(j)+bf*(sn(j)-so(j))
            if (bf.eq.1.d0) sb(j)=sn(j)
            stressNew(k,j)=(1.d0-z(1))*sb(j)/jn
            stateNew(k,j)=stateOld(k,j)+bf*de(j)
            stateNew(k,42+j)=stressNew(k,j)
            stateNew(k,70+j)=de(j)
            stateNew(k,74+j)=stressOld(k,j)
            stateNew(k,88+j)=stretchOld(k,j)
            stateNew(k,92+j)=stretchNew(k,j)
            stateNew(k,106+j)=stateOld(k,j)
            stateNew(k,130+j)=stressOld(k,j)
            stateNew(k,160+j)=sb(j)
            stateNew(k,164+j)=so(j)
            stateNew(k,118+j)=bf*v(28+j)
         end do
         mb=(sb(1)+sb(2)+sb(3))/3.d0
         qb=dsqrt(1.5d0*((sb(1)-mb)**2+(sb(2)-mb)**2+
     1                  (sb(3)-mb)**2+2.d0*sb(4)**2))
         stateNew(k,5)=(1.d0-z(1))*qb/jn
         stateNew(k,6)=(1.d0-z(1))*mb/jn
         stateNew(k,7)=stateOld(k,7)+bf*v(1)
         stateNew(k,8)=v(6)
         stateNew(k,9)=bf*v(1)
         stateNew(k,10)=v(7)/jn
         stateNew(k,11)=v(8)
         do j=1,4
            stateNew(k,11+j)=stateOld(k,11+j)+bf*v(28+j)
         end do
         stateNew(k,16)=v(2)
         stateNew(k,17)=v(9)
         stateNew(k,18)=v(10)
         stateNew(k,19)=dt
         stateNew(k,20)=tt
         stateNew(k,21)=v(11)
         stateNew(k,22)=v(12)
         stateNew(k,23)=v(10)*v(12)
         stateNew(k,24)=0.d0
         stateNew(k,25)=dmin1(1.d0,stateOld(k,25)+bf*v(14))
         stateNew(k,26)=v(15)
         stateNew(k,27)=v(16)
         stateNew(k,28)=v(14)
         stateNew(k,32)=v(18)
         stateNew(k,33)=v(19)
         stateNew(k,34)=v(17)
         stateNew(k,35)=v(20)
         stateNew(k,29)=z(5)
         if (z(6).ge.0.d0) then
            stateNew(k,30)=rc(1)+z(6)*dt
            stateNew(k,31)=stateOld(k,7)+z(6)*v(1)
         end if
         stateNew(k,36)=z(1)
         stateNew(k,37)=z(2)
         stateNew(k,38)=z(3)
         stateNew(k,39)=z(4)
         stateNew(k,40)=l0
         stateNew(k,41)=1.d0
         if (z(7).ge.0.d0) then
            stateNew(k,41)=0.d0
            stateNew(k,50)=rc(1)+z(7)*dt
            stateNew(k,51)=stateNew(k,7)
         end if
         stateNew(k,42)=1.d0
         stateNew(k,49)=stateOld(k,49)+z(13)
         stateNew(k,52)=z(2)-stateOld(k,37)
         stateNew(k,53)=0.d0
         if (stateNew(k,52).gt.0.d0) stateNew(k,53)=1.d0
         stateNew(k,48)=stateOld(k,48)+z(12)/jn
         stateNew(k,54)=totalTime
         stateNew(k,55)=z(17)/jn
         stateNew(k,56)=z(14)/jn
         stateNew(k,57)=stateOld(k,57)+bf*(v(3)-stateOld(k,57))
         if (bf.eq.1.d0) stateNew(k,57)=v(3)
         stateNew(k,58)=stateOld(k,57)
         stateNew(k,59)=v(8)
         stateNew(k,60)=v(7)/jn
         stateNew(k,61)=dmax1(stateOld(k,61),0.d0,v(7)/jn)
         stateNew(k,62)=v(9)
         stateNew(k,63)=props(20)
         stateNew(k,64)=v(13)
         stateNew(k,65)=v(24)
         stateNew(k,66)=props(22)
         stateNew(k,67)=charLength(k)
         stateNew(k,68)=jn
         stateNew(k,69)=l0
         stateNew(k,70)=props(3)+props(4)*stateOld(k,7)**
     1                 props(5)
         do j=1,5
            stateNew(k,78+j)=defgradOld(k,j)
            stateNew(k,83+j)=defgradNew(k,j)
         end do
         stateNew(k,97)=relSpinInc(k,1)
         stateNew(k,98)=density(k)
         stateNew(k,99)=stateOld(k,7)
         stateNew(k,100)=stateOld(k,48)
         stateNew(k,101)=stateOld(k,55)
         stateNew(k,102)=tempOld(k)
         stateNew(k,103)=tempNew(k)
         stateNew(k,104)=dt
         stateNew(k,105)=stepTime
         stateNew(k,106)=totalTime
C-----------------------------------------------------------------------
C     Return mechanical and plastic energies per unit mass
C-----------------------------------------------------------------------
         enerInternNew(k)=enerInternOld(k)+z(11)/r0
         enerInelasNew(k)=enerInelasOld(k)+z(12)/r0
         stateNew(k,111)=enerInternOld(k)
         stateNew(k,112)=enerInelasOld(k)
         stateNew(k,113)=enerInternNew(k)
         stateNew(k,114)=enerInelasNew(k)
         stateNew(k,115)=stateOld(k,42)
         stateNew(k,116)=stateOld(k,41)
         stateNew(k,117)=stateOld(k,36)
         stateNew(k,118)=stateOld(k,25)
         do j=1,7
            stateNew(k,122+j)=v(32+j)
         end do
         stateNew(k,135)=jo
         stateNew(k,136)=z(14)
         stateNew(k,137)=stateOld(k,137)+z(12)
         stateNew(k,138)=stateOld(k,138)+z(11)
         stateNew(k,139)=stateOld(k,139)+z(19)
         stateNew(k,140)=z(19)
         stateNew(k,141)=r0
         stateNew(k,142)=r0/jn
         stateNew(k,143)=r0/jmid
C-----------------------------------------------------------------------
C     Optional effective moduli for the stable-increment estimate
C-----------------------------------------------------------------------
c        Conservative elastic/initial-stress wave-speed envelope.
c        No fixed near-J=1 modulus is reused at other volumes.
         snorm=dmax1(s7v_norm(so)/jo,s7v_norm(sn)/jn)
         ge=dmax1(gg,gg/dmin1(jo,jn))+2.d0*snorm
         ke=dmax1(bulk,bulk/dmin1(jo,jn))+2.d0*snorm
         if (jInfoArray(5).eq.1) then
            dtArray(1+k)=ge
            dtArray(1+nblock+k)=ke
         end if
         stateNew(k,144)=ge
         stateNew(k,145)=ke
         stateNew(k,146)=z(12)
         stateNew(k,147)=z(11)
         stateNew(k,148)=z(16)
         stateNew(k,149)=z(11)/r0
         stateNew(k,150)=v(26)
         stateNew(k,151)=v(4)
         stateNew(k,152)=v(5)
         stateNew(k,153)=v(7)
         stateNew(k,154)=z(12)/r0
         stateNew(k,155)=z(15)
         stateNew(k,156)=stateOld(k,137)
         stateNew(k,157)=stateOld(k,138)
         stateNew(k,158)=dble(jInfoArray(5))
         stateNew(k,159)=dlog(jn/jo)-de(1)-de(2)-de(3)
C-----------------------------------------------------------------------
C     Write state protocols, work ledgers and diagnostic outputs
C-----------------------------------------------------------------------
         stateNew(k,160)=70409.d0
         do j=1,10
            stateNew(k,200+j)=gd(j)
         end do
         stateNew(k,47)=z(21)
         stateNew(k,208)=z(22)
         stateNew(k,209)=z(23)
         stateNew(k,211)=hmnew
         stateNew(k,212)=hmold
         stateNew(k,213)=dhm
         stateNew(k,214)=dlog(jn)
         stateNew(k,215)=v(40)
         stateNew(k,216)=v(21)-v(40)
         stateNew(k,217)=dlog(jn)-hmnew
         stateNew(k,218)=mcheck
         stateNew(k,219)=tempNew(k)-tempOld(k)
         stateNew(k,220)=1.d0
c        Diagnostics only: no transfer difference enters heat/work.
         stateNew(k,169)=psip
         stateNew(k,170)=jp
         stateNew(k,171)=s7v_norm(ds)
         stateNew(k,172)=bridge
         stateNew(k,173)=stateOld(k,173)+1.d0
         stateNew(k,174)=dble(ic(2))
         stateNew(k,175)=dble(ic(3))
         stateNew(k,176)=1.d0
         stateNew(k,177)=rc(1)
         stateNew(k,178)=rc(2)
         stateNew(k,179)=rc(3)
         stateNew(k,180)=dmin1(1.d0,
     1                        (props(9)-tt)/(props(9)-props(10)))
         stateNew(k,181)=z(6)
         stateNew(k,182)=z(7)
         stateNew(k,183)=bf
         stateNew(k,184)=z(1)-dold
         stateNew(k,185)=z(2)-stateOld(k,37)
         stateNew(k,186)=v(1)
         stateNew(k,187)=z(17)
         stateNew(k,188)=z(18)
         stateNew(k,189)=z(13)
         stateNew(k,190)=stateOld(k,190)+z(13)
         stateNew(k,191)=v(23)
         stateNew(k,192)=v(21)
         stateNew(k,193)=z(11)
         stateNew(k,194)=z(12)
         stateNew(k,195)=z(19)
         stateNew(k,196)=0.d0
         stateNew(k,197)=0.d0
         if (z(6).ge.0.d0) stateNew(k,196)=1.d0
         if (z(7).ge.0.d0) stateNew(k,197)=1.d0
         stateNew(k,198)=charLength(k)/l0
         stateNew(k,199)=qb/jn
         stateNew(k,200)=z(20)
C-----------------------------------------------------------------------
C     Final finite-value check for all state variables
C-----------------------------------------------------------------------
         do j=1,nstatev
            if (.not.s7v_finite(stateNew(k,j))) then
               write(6,*) 'S7V: nonfinite output SDV.',j
               call xplb_exit
               return
            end if
         end do
      end do
      return
      end
c
C=======================================================================
C     VEXTERNALDB: SOLVER LIFECYCLE CALLBACK
C=======================================================================
C     Records step, increment and time data for VUMAT. Only the
C     StartIncrement event enables physical material updates; no
C     material-point history is stored here.
      subroutine vexternaldb(lOp,i_Array,niArray,r_Array,nrArray)
      include 'vaba_param.inc'
      integer lOp,niArray,nrArray,i_Array(niArray),ic(4),j
      double precision r_Array(nrArray),rc(3)
      if (niArray.lt.6.or.nrArray.lt.3) then
         write(6,*) 'S7L: VEXTERNALDB interface arrays too small.'
         call xplb_exit
         return
      end if
      call s7l_context(0,ic,rc)
      ic(1)=0
      ic(2)=i_Array(3)
      ic(3)=i_Array(4)
      if (lOp.eq.0) ic(4)=i_Array(3)
      do j=1,3
         rc(j)=r_Array(j)
      end do
c     StartIncrement=3 activates; every other event deactivates.
      if (lOp.eq.3) ic(1)=1
      call s7l_context(1,ic,rc)
      if (lOp.eq.0) then
         write(6,*) 'S7L START_ANALYSIS restart_step=',ic(4)
      else if (lOp.eq.1) then
         write(6,*) 'S7L START_STEP step,increment=',ic(2),ic(3)
      else if (lOp.eq.3.and.ic(3).eq.1) then
         write(6,*) 'S7L FIRST_INCREMENT step,dt=',ic(2),rc(3)
      else if (lOp.eq.5) then
         write(6,*) 'S7L END_STEP step,increment=',ic(2),ic(3)
      else if (lOp.eq.6) then
         write(6,*) 'S7L END_ANALYSIS step,increment=',ic(2),ic(3)
      end if
      return
      end
c
C-----------------------------------------------------------------------
C     s7l_context: store/read the shared solver increment context
C-----------------------------------------------------------------------
      subroutine s7l_context(mode,ic,rc)
      implicit none
      integer mode,ic(4),saved_ic(4),j
      double precision rc(3),saved_rc(3)
      save saved_ic,saved_rc
      data saved_ic /4*0/,saved_rc /3*0.d0/
      if (mode.eq.1) then
         do j=1,4
            saved_ic(j)=ic(j)
         end do
         do j=1,3
            saved_rc(j)=rc(j)
         end do
      else
         do j=1,4
            ic(j)=saved_ic(j)
         end do
         do j=1,3
            rc(j)=saved_rc(j)
         end do
      end if
      return
      end
c
C-----------------------------------------------------------------------
C     s7l_note_probe: print the elastic-probe notice once
C-----------------------------------------------------------------------
      subroutine s7l_note_probe
      implicit none
      logical printed
      save printed
      data printed /.false./
      if (.not.printed) then
         write(6,*) 'S7L ELASTIC_PROBE history preserved.'
         printed=.true.
      end if
      return
      end
c
C=======================================================================
C     s7v_update: UNDAMAGED J2 / JOHNSON-COOK CORE
C=======================================================================
C     Compute the elastic trial, plastic correction and damage
C     initiation increment. The active wrapper supplies Cauchy stress
C     and jac=1; work is evaluated by that wrapper.
      subroutine s7v_update(p,so,ep,ro,om,de,dt,tt,jac,
     1                      first,sn,v,ierr)
      implicit none
      integer ierr,j,it
      logical first,found,s7v_finite
      double precision p(25),so(4),ep,ro,om,de(4),dt,tt,jac
      double precision sn(4),v(40),g,bk,lam,tr,trial(4),dev(4)
      double precision q,mean,w,theta,soft,dp,rate,rf,ys
      double precision lo,hi,mid,res,f0,tol,fac,qn,oldmean
      double precision eta,df1,fr,ft,ef,jci_rate
      double precision h0,rfo,y0,hp,hr,den,rhs,linear
      double precision endpoint,dpmax,dbudget
      ierr=0
      do j=1,40
         v(j)=0.d0
      end do
C-----------------------------------------------------------------------
C     Elastic constants, rate-filter weight and thermal factor
C-----------------------------------------------------------------------
      g=p(1)/(2.d0*(1.d0+p(2)))
      bk=p(1)/(3.d0*(1.d0-2.d0*p(2)))
      lam=bk-2.d0*g/3.d0
      tr=de(1)+de(2)+de(3)
      w=1.d0
      if (p(20).eq.3.d0) then
         w=p(21)
      else if (dt.gt.0.d0) then
         w=dt/(p(22)+dt)
      end if
      call s7l_thermal(tt,p(10),p(9),p(8),theta,soft,ierr)
      if (ierr.ne.0) return
C-----------------------------------------------------------------------
C     Elastic trial stress and deviatoric Mises measure
C-----------------------------------------------------------------------
      do j=1,4
         trial(j)=so(j)+2.d0*g*de(j)
         if (j.le.3) trial(j)=trial(j)+lam*tr
      end do
      mean=(trial(1)+trial(2)+trial(3))/3.d0
      do j=1,4
         dev(j)=trial(j)
         if (j.le.3) dev(j)=dev(j)-mean
      end do
      q=dsqrt(1.5d0*(dev(1)**2+dev(2)**2+dev(3)**2+
     1               2.d0*dev(4)**2))
      tol=1.d-10*dmax1(jac*p(3),q,tiny(q))
C     Evaluate old-state tangents at the supplied temperature. At p=0,
C     Hp=0 is a startup convention; it is not the analytic derivative of
C     p**n at zero when n<1.
      h0=p(3)+p(4)*ep**p(5)
      rfo=jci_rate(ro,p(6),p(7))
      y0=h0*soft*rfo
      hp=0.d0
      hr=0.d0
      if (p(6).gt.0.d0.and.ep.gt.0.d0.and.p(4).gt.0.d0) then
         hp=p(4)*p(5)*ep**(p(5)-1.d0)*soft*rfo
      end if
      if (ro.gt.p(7).and.p(6).gt.0.d0) hr=h0*soft*p(6)/ro
C-----------------------------------------------------------------------
C     C > 0: solve the linearized strain/rate consistency equation
C-----------------------------------------------------------------------
      if (p(6).gt.0.d0) then
         dp=0.d0
         den=3.d0*g+jac*(hp+hr*w/dt)
         rhs=q-jac*y0+jac*hr*w*ro
         if (.not.s7v_finite(hp).or..not.s7v_finite(hr).or.
     1       .not.s7v_finite(den).or..not.s7v_finite(rhs).or.
     2       den.le.0.d0.or.hp.lt.0.d0.or.hr.lt.0.d0) then
            ierr=30
            return
         end if
c        No additional q>old_yield gate: decaying rate history can
c        activate flow during a hold. All physical increments count.
         if (.not.first.and.rhs.gt.tol) dp=rhs/den
         dpmax=q/(3.d0*g)
         dbudget=128.d0*epsilon(dp)*dmax1(dpmax,tiny(dp))
         if (.not.s7v_finite(dp).or.dp.lt.0.d0.or.
     1       dp.gt.dpmax+dbudget) then
            ierr=30
            return
         end if
         rate=ro
         if (.not.first) rate=(1.d0-w)*ro+w*dp/dt
         rf=rfo
         ys=y0+hp*dp+hr*(rate-ro)
         if (.not.s7v_finite(ys).or.ys.le.0.d0) then
            ierr=30
            return
         end if
         if (dp.gt.0.d0) v(8)=1.d0
      else
C     C=0: solve the endpoint consistency equation by bisection.
      rate=ro
      if (.not.first) rate=(1.d0-w)*ro
      rf=jci_rate(rate,p(6),p(7))
      f0=q-jac*(p(3)+p(4)*ep**p(5))*soft*rf
      dp=0.d0
      if (.not.first.and.f0.gt.tol) then
         lo=0.d0
         hi=q/(3.d0*g)
         found=.false.
         do it=1,240
            mid=0.5d0*(lo+hi)
            rate=(1.d0-w)*ro+w*mid/dt
            rf=jci_rate(rate,p(6),p(7))
            ys=(p(3)+p(4)*(ep+mid)**p(5))*soft*rf
            res=q-3.d0*g*mid-jac*ys
            if (dabs(res).le.tol.and.hi-lo.le.
     1          1.d-13*dmax1(1.d0,ep)) then
               found=.true.
               dp=mid
               v(8)=dble(it)
               v(13)=hi-lo
               exit
            end if
            if (res.gt.0.d0) then
               lo=mid
            else
               hi=mid
            end if
         end do
         if (.not.found) then
            ierr=4
            return
         end if
      end if
      rate=ro
      if (.not.first) rate=(1.d0-w)*ro+w*dp/dt
      rf=jci_rate(rate,p(6),p(7))
      ys=(p(3)+p(4)*(ep+dp)**p(5))*soft*rf
      end if
C-----------------------------------------------------------------------
C     Record tangent strength and nonlinear endpoint diagnostics
C-----------------------------------------------------------------------
      linear=ys
      endpoint=(p(3)+p(4)*(ep+dp)**p(5))*soft*
     1         jci_rate(rate,p(6),p(7))
      v(33)=ro
      v(34)=y0
      v(35)=hp
      v(36)=hr
      v(37)=linear
      v(38)=endpoint
      if (p(6).gt.0.d0) v(39)=1.d0
C-----------------------------------------------------------------------
C     Radial stress correction, plastic tensor and residual check
C-----------------------------------------------------------------------
      fac=1.d0
      qn=q
      if (dp.gt.0.d0) then
c        Avoid cancellation when q-3Gdp is tiny near Tm.
c        Keep original return-equation residual independently.
         qn=jac*ys
         if (.not.s7v_finite(qn).or.qn.le.0.d0) then
            ierr=9
            return
         end if
         fac=qn/q
      end if
      do j=1,4
         sn(j)=fac*dev(j)
         if (j.le.3) sn(j)=sn(j)+mean
         if (dp.gt.0.d0) v(28+j)=1.5d0*dp*dev(j)/q
      end do
      res=q-3.d0*g*dp-jac*ys
      if (.not.first.and.(res.gt.1.02d0*tol.or.
     1    (dp.gt.0.d0.and.dabs(res).gt.1.02d0*tol))) then
         ierr=5
         return
      end if
C     Work and dissipation are evaluated by the finite-volume wrapper.
C-----------------------------------------------------------------------
C     Accumulate JC initiation only during eligible plastic loading
C-----------------------------------------------------------------------
C     Use effective triaxiality and raw dp/dt; stop initiation
C     integration after omega reaches one.
      if (.not.first.and.dp.gt.0.d0.and.p(17).ne.0.d0
     1    .and.om.lt.1.d0) then
         if (.not.s7v_finite(qn).or.qn.le.0.d0) then
            ierr=8
            return
         end if
         eta=mean/qn
         if (.not.s7v_finite(eta)) then
            ierr=8
            return
         end if
         call s7p_damage_factors(p,eta,dp/dt,theta,
     1                          df1,fr,ft,ef,ierr)
         if (ierr.ne.0) then
            ierr=10+ierr
            return
         end if
         v(14)=dp/ef
         v(15)=ef
         v(16)=eta
         v(17)=df1
         v(18)=fr
         v(19)=ft
         v(20)=1.d0
      end if
      v(1)=dp
      if (.not.first) v(2)=dp/dt
      v(3)=rate
      v(4)=qn
      v(5)=mean
      v(6)=ys
      v(7)=res
      v(9)=rf
      v(10)=p(3)+p(4)*(ep+dp)**p(5)
      v(11)=theta
      v(12)=soft
c     v(21:23),v(25),v(27) stay zero until wrapper assignment.
      v(24)=w
      v(26)=q
      return
      end
c
C=======================================================================
C     s7d_evolve: DAMAGE, EVENT FRACTIONS AND ACTUAL WORK
C=======================================================================
C     Interpolate the declared within-increment stress/plastic path. a
C     locates damage onset; b is the active endpoint at deletion.
C     Integrate only through b and keep D and u as separate histories.
      subroutine s7d_evolve(p,so,sn,de,v,ep,om,dold,uo,sigo,
     1                      ufo,ll,onold,jo,jn,hmo,aspin,imode,
     2                      z,ierr)
      implicit none
      integer ierr,j,imode
      double precision p(25),so(4),sn(4),de(4),v(40)
      double precision ep,om,dold,uo,sigo,ufo,ll,onold,z(24)
      double precision jo,jn,hmo,aspin,dhm,sm(4),nm(4)
      double precision a,b,dn,un,sig,uf,dp,dom,left,du,scale
      double precision g,bk,qw(4),do_(4),dn_(4),ta(4),tb(4)
      double precision mo,mn,jat,ma,mb,vol1,vol2,wdv,psiavg
      double precision wr,wp,wd,psio,psin,s7d_dot,budget
      double precision driver,dk,ddfull
      logical onset,s7v_finite
      ierr=0
      do j=1,24
         z(j)=0.d0
      end do
      z(6)=-1.d0
      z(7)=-1.d0
      z(8)=1.d0
C-----------------------------------------------------------------------
C     Validate evolution history and mode consistency
C-----------------------------------------------------------------------
      if (ll.le.0.d0.or.uo.lt.0.d0.or.
     1    (onold.ne.0.d0.and.onold.ne.1.d0)) then
         ierr=21
         return
      end if
      if (onold.eq.0.d0.and.
     1    (dold.ne.0.d0.or.uo.ne.0.d0.or.sigo.ne.0.d0.or.
     2     ufo.ne.0.d0.or.om.ge.1.d0)) then
         ierr=22
         return
      end if
      if (onold.eq.1.d0) then
         if (sigo.le.0.d0.or.ufo.le.0.d0) then
            ierr=23
            return
         end if
         if (p(17).eq.1.d0) then
            if (uo.ge.ufo) then
               ierr=23
               return
            end if
            if (dabs(dold-uo/ufo).gt.
     1          128.d0*epsilon(dold)) then
               ierr=24
               return
            end if
         end if
      end if
      if (p(17).eq.0.d0.and.(onold.ne.0.d0.or.
     1    dold.ne.0.d0.or.om.ne.0.d0)) then
         ierr=25
         return
      end if
      if (p(17).eq.0.d0) then
C     Damage off: pass through the undamaged work and diagnostics.
         z(9)=v(1)
         z(11)=v(21)
         z(12)=v(23)
         z(14)=v(22)
         z(15)=v(27)
         z(16)=v(25)
         z(17)=v(22)
         z(18)=v(27)
         z(19)=v(21)-v(25)-v(23)
         do j=1,24
            if (.not.s7v_finite(z(j))) ierr=28
         end do
         return
      end if
c     Work lives in the deformation stage, not rotated end tensors.
      do j=1,4
         sm(j)=so(j)
         nm(j)=sn(j)
      end do
      if (imode.eq.1) then
         call s7j_rotate(so,0.5d0*aspin,sm)
         call s7j_rotate(sn,-0.5d0*aspin,nm)
      end if
      mo=(sm(1)+sm(2)+sm(3))/3.d0
      mn=(nm(1)+nm(2)+nm(3))/3.d0
      do j=1,4
         do_(j)=sm(j)
         dn_(j)=nm(j)
         if (j.le.3) then
            do_(j)=do_(j)-mo
            dn_(j)=dn_(j)-mn
         end if
      end do
      dhm=de(1)+de(2)+de(3)
      g=p(1)/(2.d0*(1.d0+p(2)))
      bk=p(1)/(3.d0*(1.d0-2.d0*p(2)))
      dp=v(1)
      dom=v(14)
      dn=dold
      un=uo
      sig=sigo
      uf=ufo
      onset=onold.eq.1.d0
C-----------------------------------------------------------------------
C     Locate a new damage-onset crossing and save onset measures
C-----------------------------------------------------------------------
      a=1.d0
      b=1.d0
      if (onset) a=0.d0
      if (.not.onset.and.dom.gt.0.d0.and.om+dom.ge.1.d0) then
         a=dmax1(0.d0,dmin1(1.d0,(1.d0-om)/dom))
         jat=dexp((1.d0-a)*dlog(jo)+a*dlog(jn))
         do j=1,4
            ta(j)=do_(j)+a*(dn_(j)-do_(j))
         end do
c        Actual effective Mises at onset. The old rate factor is
c        not the returned yield stress for the tangent rate core.
         sig=dsqrt(1.5d0*s7d_dot(ta,ta))/jat
         if (.not.s7v_finite(sig).or.sig.le.0.d0) then
            ierr=26
            return
         end if
         uf=p(18)
         if (p(17).eq.2.d0) uf=2.d0*p(18)/sig
         if (.not.s7v_finite(uf).or.uf.le.0.d0) then
            ierr=26
            return
         end if
         onset=.true.
         z(6)=a
      end if
C-----------------------------------------------------------------------
C     Advance post-onset displacement and locate complete failure
C-----------------------------------------------------------------------
      if (onset.and.dp.gt.0.d0) then
      if (p(17).eq.2.d0) then
         du=ll*dp*(1.d0-a)
         if (.not.s7v_finite(ll*dp).or.
     1       .not.s7v_finite(du)) then
            ierr=29
            return
         end if
         if (du.gt.0.d0) then
c        Reuse the Cauchy core's old-state tangent intercept.
c        Hr is zero for C=0 or old rate <= reference: no guessed
c        logarithm branch and no negative-drive clipping here.
         call s7d_energy_driver(v,p(18),driver,dk,ierr)
         if (ierr.ne.0) return
         ddfull=dk*du
         if (.not.s7v_finite(ddfull)) then
            ierr=29
            return
         end if
         z(21)=driver
         z(22)=dk
         z(23)=ddfull
         left=1.d0-dold
         if (ddfull.ge.left) then
            b=dmin1(1.d0,a+(1.d0-a)*(left/ddfull))
            un=uo+ll*dp*(b-a)
            dn=1.d0
            z(7)=b
         else
            un=uo+du
            dn=dmin1(1.d0,dold+ddfull)
            if (dn.ge.1.d0) z(7)=1.d0
         end if
         end if
      else
C     Displacement mode: fixed uf with D=u/uf.
         left=uf-uo
         du=ll*dp*(1.d0-a)
         if (.not.s7v_finite(ll*dp).or.
     1       .not.s7v_finite(du)) then
            ierr=29
            return
         end if
         if (du.ge.left) then
            b=dmin1(1.d0,a+left/(ll*dp))
            un=uf
            dn=1.d0
            z(7)=b
         else
            un=uo+du
            dn=dmin1(1.d0,un/uf)
            if (dn.ge.1.d0) then
               b=1.d0
               un=uf
               z(7)=b
            end if
         end if
      end if
      end if
C-----------------------------------------------------------------------
C     Evaluate instantaneous spring norms and damage release
C-----------------------------------------------------------------------
c     Spring norms are instantaneous diagnostics, not signed ledger.
      call s7d_spring(0.d0,jo,jn,hmo,dhm,do_,dn_,g,bk,
     1                psio,ierr)
      if (ierr.ne.0) return
      call s7d_spring(b,jo,jn,hmo,dhm,do_,dn_,g,bk,
     1                psin,ierr)
      if (ierr.ne.0) return
      psiavg=0.d0
      wd=0.d0
      if (dn.gt.dold) then
         call s7d_release(a,b,jo,jn,hmo,dhm,do_,dn_,g,bk,
     1                    psiavg,ierr)
         if (ierr.ne.0) return
         wd=(dn-dold)*psiavg
      end if
C-----------------------------------------------------------------------
C     Integrate mechanical/plastic work with damage degradation
C-----------------------------------------------------------------------
C     The weight is 1-D on each segment; the interval stops at b.
      if (dold.eq.0.d0.and.dn.eq.0.d0) then
c        No perturbation to the pre-onset material work or heat.
         wr=v(21)
         wp=v(23)
      else
         do j=1,4
            qw(j)=0.d0
         end do
         call s7d_segment(0.d0,a,1.d0-dold,1.d0-dold,
     1                    do_,dn_,qw)
         call s7d_segment(a,b,1.d0-dold,1.d0-dn,
     1                    do_,dn_,qw)
         wdv=s7d_dot(qw,de)
         wp=s7d_dot(qw,v(29))
         call s7d_volseg(0.d0,a,1.d0-dold,1.d0-dold,
     1                  jo,jn,hmo,dhm,bk,vol1,ierr)
         if (ierr.ne.0) return
         call s7d_volseg(a,b,1.d0-dold,1.d0-dn,
     1                  jo,jn,hmo,dhm,bk,vol2,ierr)
         if (ierr.ne.0) return
         wr=wdv+vol1+vol2
c        Only floating-point contraction error may be rounded out.
         scale=dsqrt(s7d_dot(qw,qw)*s7d_dot(v(29),v(29)))
         budget=128.d0*epsilon(wp)*dmax1(scale,tiny(wp))
         if (.not.s7v_finite(scale).or.wp.lt.-budget) then
            ierr=27
            return
         end if
         if (wp.lt.0.d0) wp=0.d0
      end if
C-----------------------------------------------------------------------
C     Return damage, event positions and reference-volume energies
C-----------------------------------------------------------------------
      z(1)=dn
      z(2)=un
      z(3)=sig
      z(4)=uf
      if (onset) z(5)=1.d0
      z(8)=b
      z(9)=b*dp
      z(11)=wr
      z(12)=wp
      z(13)=wd
      z(15)=v(27)
      z(16)=wr-wp-wd
      z(14)=v(27)+z(16)
c     A hypoelastic work ledger is not reset to zero on deletion.
      z(17)=psin
      z(18)=psio
      z(19)=wr-z(16)-wp-wd
      z(20)=psiavg
      do j=1,24
         if (.not.s7v_finite(z(j))) ierr=28
      end do
      return
      end
c
C-----------------------------------------------------------------------
C     s7d_energy_driver: incremental energy-softening slope
C-----------------------------------------------------------------------
C     driver=Yold-Hrate*w*rold; dD/du=driver/(2*Gf). v34=Yold at current
C     T; v36=Hrate; v24=w; v33=rold. For C=0 the driver is H(pold)*S(T).
C     Only active plastic increments in energy mode call this helper.
      subroutine s7d_energy_driver(v,gf,driver,dk,ierr)
      implicit none
      integer ierr
      double precision v(40),gf,driver,dk,correction
      logical s7v_finite
      ierr=0
      driver=0.d0
      dk=0.d0
      correction=v(36)*v(24)*v(33)
      driver=v(34)-correction
      if (.not.s7v_finite(correction).or.
     1    .not.s7v_finite(driver).or.driver.le.0.d0.or.
     2    .not.s7v_finite(gf).or.gf.le.0.d0) then
         ierr=31
         return
      end if
      dk=0.5d0*driver/gf
      if (.not.s7v_finite(dk).or.dk.le.0.d0) ierr=31
      return
      end
c
C-----------------------------------------------------------------------
C     s7d_segment: integrate a weighted linear stress segment
C-----------------------------------------------------------------------
C     Accumulate integral[g(a)*tau(a)] with linear g=1-D. This
C     integration vector is distinct from damage-release energy.
      subroutine s7d_segment(x,y,gx,gy,so,sn,qw)
      implicit none
      integer j
      double precision x,y,gx,gy,so(4),sn(4),qw(4),h,i0,i1
      h=y-x
      if (h.le.0.d0) return
      i0=h*(gx+gy)/2.d0
      i1=x*i0+h*h*(gx+2.d0*gy)/6.d0
      do j=1,4
         qw(j)=qw(j)+i0*so(j)+i1*(sn(j)-so(j))
      end do
      return
      end
c
C-----------------------------------------------------------------------
C     s7d_dot: tensor contraction with double shear weight
C-----------------------------------------------------------------------
      double precision function s7d_dot(a,b)
      implicit none
      double precision a(4),b(4)
      s7d_dot=a(1)*b(1)+a(2)*b(2)+a(3)*b(3)+
     1        2.d0*a(4)*b(4)
      return
      end
c

C=======================================================================
C     s7l_thermal: STABLE SOLID-STATE THERMAL SOFTENING
C=======================================================================
C     Evaluate Tstar and 1-Tstar**m without a near-melt strength floor.
C     Series expansions avoid cancellation near Tm. Invalid or
C     nonrepresentable solid states return an error.
      subroutine s7l_thermal(tt,tref,tm,mm,theta,soft,ierr)
      implicit none
      integer ierr
      double precision tt,tref,tm,mm,theta,soft,d,lth,x
      logical s7v_finite
      ierr=0
      theta=0.d0
      soft=1.d0
      if (.not.s7v_finite(tt).or.tt.le.0.d0.or.tt.ge.tm.or.
     1    .not.s7v_finite(mm).or.mm.le.0.d0.or.
     2    tref.le.0.d0.or.tm.le.tref) then
         ierr=9
         return
      end if
      if (tt.le.tref) return
      theta=(tt-tref)/(tm-tref)
      d=(tm-tt)/(tm-tref)
      if (d.lt.1.d-4) then
c        log1p(-d), using the actual representable Tm-T gap.
         lth=-d*(1.d0+d*(0.5d0+d*(1.d0/3.d0+
     1       d*(0.25d0+d*(0.2d0+d/6.d0)))))
      else
         lth=dlog(theta)
      end if
      x=mm*lth
      if (dabs(x).lt.1.d-4) then
c        -expm1(x), avoiding loss for small m or T close to Tm.
         soft=-x*(1.d0+x*(0.5d0+x*(1.d0/6.d0+
     1        x*(1.d0/24.d0+x*(1.d0/120.d0+x/720.d0)))))
      else
         soft=1.d0-dexp(x)
      end if
      if (.not.s7v_finite(soft).or.soft.le.0.d0.or.
     1    soft.gt.1.d0) ierr=9
      return
      end
c
C-----------------------------------------------------------------------
C     Tensor and numerical utilities
C-----------------------------------------------------------------------
C     s7v_det: determinant for F ordered 11,22,33,12,21.
      double precision function s7v_det(f)
      implicit none
      double precision f(5)
      s7v_det=f(3)*(f(1)*f(2)-f(4)*f(5))
      end
C-----------------------------------------------------------------------
C     s7v_norm: tensor norm for stress ordered 11,22,33,12
C-----------------------------------------------------------------------
      double precision function s7v_norm(s)
      implicit none
      double precision s(4)
      s7v_norm=dsqrt(s(1)**2+s(2)**2+s(3)**2+2.d0*s(4)**2)
      end
C-----------------------------------------------------------------------
C     s7v_psi: quadratic elastic diagnostic (inactive helper)
C-----------------------------------------------------------------------
C     Retained unchanged; not used by the active VUMAT call path.
      double precision function s7v_psi(s,g,bk)
      implicit none
      double precision s(4),g,bk,p,q2
      p=(s(1)+s(2)+s(3))/3.d0
      q2=0.5d0*((s(1)-s(2))**2+(s(2)-s(3))**2+
     1          (s(3)-s(1))**2)+3.d0*s(4)**2
      s7v_psi=q2/(6.d0*g)+p*p/(2.d0*bk)
      end
C-----------------------------------------------------------------------
C     s7v_finite: reject NaN and nonfinite scalar values
C-----------------------------------------------------------------------
      logical function s7v_finite(x)
      implicit none
      double precision x
      s7v_finite=x.eq.x.and.dabs(x).le.huge(x)
      end

C=======================================================================
C     s7p_parameters: CHECK MATERIAL CONSTANTS
C=======================================================================
C     Check finite constants and constitutive/filter bounds. The VUMAT
C     entry point checks modes, density and interface size.
      subroutine s7p_parameters(props,ierr)
      implicit none
      integer ierr,j
      double precision props(24)
      ierr=0
      do j=1,24
         if (props(j).ne.props(j).or.dabs(props(j)).gt.1.d100)
     1      then
            ierr=j
            return
         end if
      end do
      if (props(1).le.0.d0) ierr=1
      if (props(2).le.-1.d0.or.props(2).ge.0.5d0) ierr=2
      if (props(3).le.0.d0) ierr=3
      if (props(4).lt.0.d0) ierr=4
      if (props(5).le.0.d0.or.props(5).gt.1.d0) ierr=5
      if (props(6).lt.0.d0) ierr=6
      if (props(7).le.0.d0) ierr=7
      if (props(8).le.0.d0) ierr=8
      if (props(9).le.props(10)) ierr=9
      if (props(10).le.0.d0) ierr=10
      if (props(16).le.0.d0) ierr=16
      if (props(20).ne.2.d0.and.props(20).ne.3.d0) ierr=20
      if (props(21).le.0.d0.or.props(21).gt.1.d0) ierr=21
      if (props(22).lt.0.d0) ierr=22
      if (props(20).eq.3.d0.and.props(22).ne.0.d0) ierr=22
      return
      end
c
C-----------------------------------------------------------------------
C     s7p_damage_factors: evaluate the three JC initiation factors
C-----------------------------------------------------------------------
C     eta is tensile-positive mean stress divided by effective Mises.
C     Rate factor: 1+D4*log(max(1,raw_rate/reference)). Temperature
C     factor: 1+D5*Tstar. Require positive finite factors. Error codes:
C     1 triaxiality, 2 rate, 3 temperature, 4 product, 5 input. Log
C     scaling limits exponential/product overflow.
      subroutine s7p_damage_factors(props,eta,rate,theta,
     1                            df1,fr,ft,ef,ierr)
      implicit none
      integer ierr
      double precision props(24),eta,rate,theta,df1,fr,ft,ef
      double precision arg,logterm,dterm,lr,lf1,lfr,lft,le
      double precision logmax,logsaf
      ierr=0
      df1=0.d0
      fr=0.d0
      ft=0.d0
      ef=0.d0
      logmax=dlog(huge(1.d0))
      logsaf=dmin1(logmax,-dlog(tiny(1.d0)))
      if (eta.ne.eta.or.dabs(eta).gt.huge(eta).or.
     1    rate.ne.rate.or.rate.lt.0.d0.or.
     2    rate.gt.huge(rate).or.theta.ne.theta.or.
     3    theta.lt.0.d0.or.theta.gt.1.d0.or.
     4    props(16).le.0.d0) then
         ierr=5
         return
      end if
      df1=props(11)
c     D3 is immaterial when D2=0; do not evaluate its exponent.
      if (props(12).ne.0.d0) then
         arg=-props(13)*eta
         logterm=dlog(dabs(props(12)))+arg
         if (logterm.ne.logterm.or.logterm.gt.logmax) then
            ierr=1
            return
         end if
c        Retain the old arithmetic in its safe ordinary range.
c        Large negative arguments underflow toward zero safely.
c        Log scaling covers tiny D2 times a large exponent.
         if (dabs(arg).le.600.d0) then
            dterm=props(12)*dexp(arg)
         else
            dterm=dsign(dexp(logterm),props(12))
         end if
         df1=props(11)+dterm
      end if
      if (df1.ne.df1.or.df1.le.0.d0.or.
     1    df1.gt.huge(df1)) then
         ierr=1
         return
      end if
c     log(max(1,raw_rate/reference)) without ratio overflow.
      lr=0.d0
      if (rate.gt.props(16)) lr=dlog(rate)-dlog(props(16))
      fr=1.d0+props(14)*lr
      if (fr.ne.fr.or.fr.le.0.d0.or.fr.gt.huge(fr)) then
         ierr=2
         return
      end if
      ft=1.d0+props(15)*theta
      if (ft.ne.ft.or.ft.le.0.d0.or.ft.gt.huge(ft)) then
         ierr=3
         return
      end if
      lf1=dlog(df1)
      lfr=dlog(fr)
      lft=dlog(ft)
      le=lf1+lfr+lft
      if (le.gt.logmax) then
         ierr=4
         return
      end if
c     Preserve usual product rounding; scale extreme products.
      if (dabs(lf1)+dabs(lfr)+dabs(lft).lt.logsaf) then
         ef=df1*fr*ft
      else
         ef=dexp(le)
      end if
      if (ef.ne.ef.or.ef.le.0.d0.or.ef.gt.huge(ef)) ierr=4
      return
      end
c
C-----------------------------------------------------------------------
C     jci_rate: flow-rate multiplier, unity below reference rate
C-----------------------------------------------------------------------
      double precision function jci_rate(rate,cc,ref)
      implicit none
      double precision rate,cc,ref
      jci_rate=1.d0
      if (cc.gt.0.d0.and.rate.gt.ref) then
         jci_rate=1.d0+cc*(dlog(rate)-dlog(ref))
      end if
      return
      end

c
C=======================================================================
C     RETAINED VOLUME HELPERS: OUTSIDE THE ACTIVE CALL PATH
C=======================================================================
C     s7a_volpsi, s7a_psi and s7a_volume are retained unchanged. Their
C     total-volume formulation does not replace the active
C     mechanical-volume treatment used with thermal expansion.
C     s7a_volpsi evaluates K*(J*ln(J)-J+1) stably near J=1.
      double precision function s7a_volpsi(jac,bk)
      implicit none
      double precision jac,bk,x
      x=dlog(jac)
c     Stable exp(x)*(x-1)+1 near the stress-free reference state.
      if (dabs(x).lt.1.d-3) then
         s7a_volpsi=bk*x*x*(0.5d0+x*(1.d0/3.d0+
     1    x*(1.d0/8.d0+x*(1.d0/30.d0+x*(1.d0/144.d0+
     2    x*(1.d0/840.d0+x/5760.d0))))))
      else
         s7a_volpsi=bk*(jac*x-jac+1.d0)
      end if
      return
      end
c
C-----------------------------------------------------------------------
C     s7a_psi: combine deviatoric and volume energy diagnostics
C-----------------------------------------------------------------------
      double precision function s7a_psi(s,jac,g,bk)
      implicit none
      double precision s(4),jac,g,bk,q2,s7a_volpsi
      q2=0.5d0*((s(1)-s(2))**2+(s(2)-s(3))**2+
     1          (s(3)-s(1))**2)+3.d0*s(4)**2
      s7a_psi=q2/(6.d0*g)+s7a_volpsi(jac,bk)
      return
      end
c
C-----------------------------------------------------------------------
C     s7a_volume: retained volume-only stress/work transformation
C-----------------------------------------------------------------------
      subroutine s7a_volume(so,sn,de,jo,jn,g,bk,v,ierr)
      implicit none
      integer j,ierr
      double precision so(4),sn(4),de(4),jo,jn,g,bk,v(40)
      double precision mo,mn,newmean,vo,vn,po,pn,wdev
      double precision s7a_volpsi,s7a_psi
      logical s7v_finite
      ierr=0
      if (jo.le.0.d0.or.jn.le.0.d0) then
         ierr=1
         return
      end if
      mo=(so(1)+so(2)+so(3))/3.d0
      mn=(sn(1)+sn(2)+sn(3))/3.d0
      vo=s7a_volpsi(jo,bk)
      vn=s7a_volpsi(jn,bk)
      po=s7a_psi(so,jo,g,bk)
      pn=s7a_psi(sn,jn,g,bk)
      wdev=(so(4)+sn(4))*de(4)
      do j=1,3
         wdev=wdev+0.5d0*((so(j)-mo)+(sn(j)-mn))*de(j)
      end do
      newmean=jn*bk*dlog(jn)
      do j=1,3
         sn(j)=(sn(j)-mn)+newmean
      end do
      v(5)=newmean
      v(21)=wdev+(vn-vo)
      v(22)=pn
      v(25)=pn-po
      v(27)=po
c     v(23), plastic work, and every flow/rate quantity are untouched.
      do j=1,4
         if (.not.s7v_finite(sn(j))) ierr=2
      end do
      do j=1,40
         if (.not.s7v_finite(v(j))) ierr=3
      end do
      return
      end

c
C=======================================================================
C     s7c_update: STRESS MEASURES AND FINITE-VOLUME WORK
C=======================================================================
C     Convert saved tau to Cauchy stress for the constitutive core.
C     Restore tau=J*sigma_eff and effective Cauchy mean stress K*hm
C     using mechanical volume strain hm. Integrate work per reference
C     volume and keep the signed ledger separate from spring energy.
      subroutine s7c_update(p,so,ep,ro,om,de,dt,tt,jo,jn,
     1                      enold,hmold,first,sn,v,ierr)
      implicit none
      integer ierr,j
      logical first,s7v_finite
      double precision p(25),so(4),ep,ro,om,de(4),dt,tt,jo,jn
      double precision enold,hmold,sn(4),v(40),co(4),cn(4)
      double precision bk,mo,mn,newmean,wdev,work,wvol,wp
      double precision scale,pbudget,s7v_norm,dhm,hmnew
      ierr=0
      if (.not.s7v_finite(jo).or..not.s7v_finite(jn).or.
     1    jo.le.0.d0.or.jn.le.0.d0.or.
     2    .not.s7v_finite(enold).or..not.s7v_finite(ep).or.
     3    .not.s7v_finite(ro).or.ep.lt.0.d0.or.ro.lt.0.d0.or.
     4    .not.s7v_finite(hmold)) then
         ierr=20
         return
      end if
      do j=1,4
         co(j)=so(j)/jo
      end do
c     The rate-order core receives Cauchy stress and jac=1.
c     Plastic flow uses the actual strainInc and full physical dt.
      call s7v_update(p,co,ep,ro,om,de,dt,tt,1.d0,
     1                first,cn,v,ierr)
      if (ierr.ne.0) return
C-----------------------------------------------------------------------
C     Reconstruct Kirchhoff stress from mechanical volume history
C-----------------------------------------------------------------------
      bk=p(1)/(3.d0*(1.d0-2.d0*p(2)))
      mo=(so(1)+so(2)+so(3))/3.d0
      mn=(cn(1)+cn(2)+cn(3))/3.d0
      dhm=de(1)+de(2)+de(3)
      hmnew=hmold+dhm
      newmean=jn*bk*hmnew
      do j=1,3
         sn(j)=jn*(cn(j)-mn)+newmean
      end do
      sn(4)=jn*cn(4)
C-----------------------------------------------------------------------
C     Mechanical/plastic work with the tensor-shear convention
C-----------------------------------------------------------------------
c     Tensor shear has multiplicity two. Plastic flow is traceless.
      wdev=(so(4)+sn(4))*de(4)
      wp=(so(4)+sn(4))*v(32)
      do j=1,3
         wdev=wdev+0.5d0*((so(j)-mo)+
     1        (sn(j)-newmean))*de(j)
         wp=wp+0.5d0*((so(j)-mo)+
     1        (sn(j)-newmean))*v(28+j)
      end do
      call s7t_volwork(jo,jn,hmold,dhm,bk,wvol,ierr)
      if (ierr.ne.0) return
      work=wdev+wvol
      v(40)=wvol
C-----------------------------------------------------------------------
C     Reject negative plastic work beyond roundoff tolerance
C-----------------------------------------------------------------------
c     Bound double arithmetic in the stress/plastic-strain contraction.
c     This bound depends on input scales, not on the observed residual.
      scale=0.5d0*(s7v_norm(so)+s7v_norm(sn))*s7v_norm(v(29))
      pbudget=128.d0*epsilon(wp)*dmax1(scale,tiny(wp))
      if (.not.s7v_finite(wp).or..not.s7v_finite(pbudget)) then
         ierr=24
         return
      end if
      if (wp.lt.-pbudget) then
c        An under-resolved reversal is not repaired by zeroing heat.
         ierr=6
         return
      end if
      if (wp.lt.0.d0) wp=0.d0
C     Return Kirchhoff-scale stress diagnostics and plastic strain.
      v(4)=jn*v(4)
      v(5)=newmean
      v(7)=jn*v(7)
      v(26)=jn*v(26)
      v(21)=work
      v(22)=enold+work-wp
      v(23)=wp
      v(25)=work-wp
      v(27)=enold
C     The signed ledger accumulates mechanical minus plastic work; it is
C     not clamped or replaced by an instantaneous potential.
      do j=1,4
         if (.not.s7v_finite(sn(j))) ierr=23
      end do
      do j=1,40
         if (.not.s7v_finite(v(j))) ierr=24
      end do
      return
      end

C=======================================================================
C     s7j_update: JAUMANN UPDATE IN THE GREEN-NAGHDI FRAME
C=======================================================================
C     Relative spin is A=W-Omega; relSpinInc(1)=dt*A21. Apply half-spin,
C     one full-dt deformation update, then half-spin. Plastic flow and
C     work use the middle deformation stage. The two spin stages do zero
C     work and retain the old input tau.
      subroutine s7j_update(p,so,ep,ro,om,de,dt,tt,jo,jn,
     1                      enold,hmold,aspin,first,sn,v,gd,ierr)
      implicit none
      integer ierr,j
      logical first,s7v_finite
      double precision p(25),so(4),ep,ro,om,de(4),dt,tt,jo,jn
      double precision enold,hmold,aspin,sn(4),v(40),gd(10)
      double precision sm(4),nm(4),half,s7v_norm
      ierr=0
      if (.not.s7v_finite(aspin)) then
         ierr=40
         return
      end if
      half=0.5d0*aspin
      call s7j_rotate(so,half,sm)
      call s7c_update(p,sm,ep,ro,om,de,dt,tt,jo,jn,
     1                enold,hmold,first,nm,v,ierr)
      if (ierr.ne.0) return
      call s7j_rotate(nm,half,sn)
      gd(1)=1.d0
      gd(2)=aspin
      gd(3)=half
      gd(4)=s7v_norm(sm)-s7v_norm(so)
      gd(5)=s7v_norm(sn)-s7v_norm(nm)
      gd(6)=sm(1)+sm(2)+sm(3)-so(1)-so(2)-so(3)
      gd(7)=sn(1)+sn(2)+sn(3)-nm(1)-nm(2)-nm(3)
      gd(8)=0.d0
      gd(9)=0.d0
      gd(10)=1.d0
      do j=1,4
         if (.not.s7v_finite(sn(j))) ierr=41
      end do
      do j=1,10
         if (.not.s7v_finite(gd(j))) ierr=42
      end do
      return
      end

C-----------------------------------------------------------------------
C     s7j_rotate: rotate a symmetric plane-strain tensor
C-----------------------------------------------------------------------
C     Order 11,22,33,12; R(a)=[[cos(a),-sin(a)],[sin(a),cos(a)]]. Local
C     copies make input/output aliasing safe.
      subroutine s7j_rotate(x,a,y)
      implicit none
      double precision x(4),a,y(4),co,si,xx,yy,zz,xy
      co=dcos(a)
      si=dsin(a)
      xx=x(1)
      yy=x(2)
      zz=x(3)
      xy=x(4)
      y(1)=co*co*xx+si*si*yy-2.d0*co*si*xy
      y(2)=si*si*xx+co*co*yy+2.d0*co*si*xy
      y(3)=zz
      y(4)=co*si*(xx-yy)+(co*co-si*si)*xy
      return
      end


C=======================================================================
C     s7t_volwork: MECHANICAL VOLUME-WORK INTEGRAL
C=======================================================================
C     Use J(x)=Jo*exp(a*x), hm(x)=hmo+x*dhm, a=ln(Jn)-ln(Jo).
C     Wvol=K*dhm*integral[J(x)*hm(x)] over x in [0,1]. For zero
C     mechanical volume increment, volume work is zero. Stable moments
C     handle nearly equal endpoint volumes.
      subroutine s7t_volwork(jo,jn,hmo,dhm,bk,wvol,ierr)
      implicit none
      integer ierr,n
      double precision jo,jn,hmo,dhm,bk,wvol,a,b0,b1,term
      logical s7v_finite
      ierr=0
      wvol=0.d0
      if (.not.s7v_finite(jo).or..not.s7v_finite(jn).or.
     1    .not.s7v_finite(hmo).or..not.s7v_finite(dhm).or.
     2    .not.s7v_finite(bk).or.jo.le.0.d0.or.
     3    jn.le.0.d0.or.bk.le.0.d0) then
         ierr=43
         return
      end if
      if (dhm.eq.0.d0) return
      a=dlog(jn)-dlog(jo)
      if (dabs(a).lt.1.d-2) then
c        Sum a**n/n!/(n+1 or n+2), including exact a=0 limit.
         b0=1.d0
         b1=0.5d0
         term=1.d0
         do n=1,12
            term=term*a/dble(n)
            b0=b0+term/dble(n+1)
            b1=b1+term/dble(n+2)
         end do
         b0=jo*b0
         b1=jo*b1
      else
         b0=(jn-jo)/a
         b1=(jn*(a-1.d0)+jo)/(a*a)
      end if
      wvol=bk*dhm*(hmo*b0+dhm*b1)
      if (.not.s7v_finite(wvol)) ierr=44
      return
      end

C-----------------------------------------------------------------------
C     s7d_moments: exponential moments for volume integration
C-----------------------------------------------------------------------
C     m(k+1)=integral[J0*exp(a*t)*t**k], t in [0,1], k=0,1,2. Use series
C     near equal volumes and endpoint formulas otherwise.
      subroutine s7d_moments(j0,j1,m,ierr)
      implicit none
      integer ierr,n,k
      double precision j0,j1,m(3),a,term
      logical s7v_finite
      ierr=0
      if (.not.s7v_finite(j0).or..not.s7v_finite(j1).or.
     1    j0.le.0.d0.or.j1.le.0.d0) then
         ierr=45
         return
      end if
      a=dlog(j1)-dlog(j0)
      if (dabs(a).le.0.5d0) then
         do k=1,3
            m(k)=1.d0/dble(k)
         end do
         term=1.d0
         do n=1,24
            term=term*a/dble(n)
            do k=1,3
               m(k)=m(k)+term/dble(n+k)
            end do
            if (dabs(term).le.0.25d0*epsilon(term)) exit
         end do
         do k=1,3
            m(k)=j0*m(k)
         end do
      else
         m(1)=(j1-j0)/a
         m(2)=(j1-m(1))/a
         m(3)=(j1-2.d0*m(2))/a
      end if
      do k=1,3
         if (.not.s7v_finite(m(k)).or.m(k).le.0.d0) ierr=45
      end do
      return
      end
c
C-----------------------------------------------------------------------
C     s7d_volseg: degraded volume work on an active segment
C-----------------------------------------------------------------------
C     Integrate linear damage weight and mechanical volume strain with
C     exponential J between the segment endpoints x and y.
      subroutine s7d_volseg(x,y,gx,gy,jo,jn,hmo,dhm,bk,
     1                     work,ierr)
      implicit none
      integer ierr
      double precision x,y,gx,gy,jo,jn,hmo,dhm,bk,work
      double precision h,j0,j1,hm0,dh,gstep,m(3)
      logical s7v_finite
      ierr=0
      work=0.d0
      h=y-x
      if (h.le.0.d0.or.dhm.eq.0.d0) return
      j0=dexp((1.d0-x)*dlog(jo)+x*dlog(jn))
      j1=dexp((1.d0-y)*dlog(jo)+y*dlog(jn))
      call s7d_moments(j0,j1,m,ierr)
      if (ierr.ne.0) return
      hm0=hmo+x*dhm
      dh=h*dhm
      gstep=gy-gx
      work=bk*dhm*h*(gx*hm0*m(1)+
     1       (gx*dh+gstep*hm0)*m(2)+gstep*dh*m(3))
      if (.not.s7v_finite(work)) ierr=46
      return
      end
c
C-----------------------------------------------------------------------
C     s7d_spring: instantaneous elastic norm for damage release
C-----------------------------------------------------------------------
C     Nonnegative reference-volume diagnostic used for damage release;
C     it does not overwrite the signed mechanical work ledger.
      subroutine s7d_spring(x,jo,jn,hmo,dhm,so,sn,g,bk,
     1                     psi,ierr)
      implicit none
      integer ierr,j
      double precision x,jo,jn,hmo,dhm,so(4),sn(4),g,bk,psi
      double precision jt,hm,st(4),s7d_dot
      logical s7v_finite
      ierr=0
      jt=dexp((1.d0-x)*dlog(jo)+x*dlog(jn))
      hm=hmo+x*dhm
      do j=1,4
         st(j)=so(j)+x*(sn(j)-so(j))
      end do
      psi=s7d_dot(st,st)/(4.d0*g*jt)+0.5d0*bk*jt*hm*hm
      if (.not.s7v_finite(psi).or.psi.lt.0.d0) ierr=47
      return
      end
c
C-----------------------------------------------------------------------
C     s7d_release: mean spring norm during damage growth
C-----------------------------------------------------------------------
C     Exponential moments integrate the squared deviatoric stress/J and
C     J*hm**2 along the declared path. The caller computes
C     damage-release energy as delta_D times this mean norm.
      subroutine s7d_release(x,y,jo,jn,hmo,dhm,so,sn,g,bk,
     1                      avg,ierr)
      implicit none
      integer ierr,j
      double precision x,y,jo,jn,hmo,dhm,so(4),sn(4),g,bk,avg
      double precision ja,jb,ma,mb,ta(4),tb(4),d(4),m(3),r(3)
      double precision c0,c1,c2,dev,vol,scale,budget,s7d_dot
      logical s7v_finite
      ierr=0
      avg=0.d0
      if (y.le.x) then
         call s7d_spring(x,jo,jn,hmo,dhm,so,sn,g,bk,
     1                   avg,ierr)
         return
      end if
      ja=dexp((1.d0-x)*dlog(jo)+x*dlog(jn))
      jb=dexp((1.d0-y)*dlog(jo)+y*dlog(jn))
      call s7d_moments(ja,jb,m,ierr)
      if (ierr.ne.0) return
      call s7d_moments(1.d0/ja,1.d0/jb,r,ierr)
      if (ierr.ne.0) return
      do j=1,4
         ta(j)=so(j)+x*(sn(j)-so(j))
         tb(j)=so(j)+y*(sn(j)-so(j))
         d(j)=tb(j)-ta(j)
      end do
      c0=s7d_dot(ta,ta)
      c1=2.d0*s7d_dot(ta,d)
      c2=s7d_dot(d,d)
      dev=(c0*r(1)+c1*r(2)+c2*r(3))/(4.d0*g)
      ma=hmo+x*dhm
      mb=(y-x)*dhm
      vol=0.5d0*bk*(ma*ma*m(1)+
     1                      2.d0*ma*mb*m(2)+mb*mb*m(3))
      avg=dev+vol
      scale=(dabs(c0*r(1))+dabs(c1*r(2))+
     1       dabs(c2*r(3)))/(4.d0*g)+
     2       0.5d0*bk*(ma*ma*m(1)+
     3       2.d0*dabs(ma*mb)*m(2)+mb*mb*m(3))
      budget=128.d0*epsilon(avg)*dmax1(scale,tiny(avg))
      if (.not.s7v_finite(avg).or..not.s7v_finite(scale).or.
     1    avg.lt.-budget) then
         ierr=48
         return
      end if
      if (avg.lt.0.d0) avg=0.d0
      return
      end
