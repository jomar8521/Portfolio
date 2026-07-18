%% Jenna Omar ENAE404 0101 HW #6

%% Q1 Lamberts problem

% Code to solve Lambert’s problem. 
    %Motivation: Desire to predict orbit of cones
    %Modern Uses: Trajectory design, Orbit determination

%Assumptions: 1. The orbits are about Earth, 
%             2. r0 rf are given in inertial frame measured from the center of
%             the earth
%             3. all angle measurements are in radians 
%             4. Keplerian motion


% Parameters: 
%~~~~~~~~~~~~~~
% Input: initial, and final positions, the time of flight,

%       - r0= [1x3]: unit:(km) (inertial frame) : intial position
%       - rf= [1x3]:  unit:(km) (inertial frame) : final position
%       - tof= scalar: unit: (sec) : Change in time for the flight
%                                   (time(intial) - time(final))
%       - dm= +1 : short way transfer (change in true anomaly < pi)
%             -1 : long way transfer  (change in true anomaly > pi)
%
% Output:  initial and final velocity vectors, the eccentricity,
%           and the radius of periapsis of the transfer orbit. 

%       - v0= [1x3]:  unit:(km) (inertial frame) : intial position
%       - vf= [1x3]:  unit:(km) (inertial frame) : final position
%       - e = scalar: unit:(dimensionless) : eccentricity of Transfer orbit
%       - rp= [1x3]:  unit(km)  (inertial frame) : radius of periapsis for
%                                                   Transfer orbit 





%Q1) values + function call
r01= [8000, 0, 0 ]; rf1=[7000, 7000, 0]; tof1=3600 ; dm1= 1;    %case 1

re=6371; %volumetric mean radius of earth (km)

r02= re*[.5, .6, .7]; rf2= re*[0, -1, 0]; tof2= 16135; dm2=-1;   %case 2 



[v01, vf1] = lambert(r01, rf1, tof1, dm1) 



%end of Q1) (excluding function defintion)







function [v0, vf, ] = lambert(r0, rf, tof, dm) 

[r0x, r0y, r0z] = [r0(:,1) , r0(:,2) , r0(:,3)];
[rfx, rfy, rfz] = [rf(:,1) , rf(:,2) , rf(:,3)];
            %store from index the directional components of inital and
            %final position vectors (faster computationally to do math with
            %indicies instead of built in functions (ie: dot(A,B))

mag_r0= (r0x^2+r0y^2+r0z^2)^.5;
mag_rf= (rfx^2+rfy^2+rfz^2)^.5;


dot_r0_rf= r0x*rfx+r0y*rfy+r0z*rfz;
    %inner product of r0,rf

del_nu=acos(dot_r0_rf/(mag_rf*mag_r0));
A=dm*(mag_r0*mag_rf*(1+cos(del_nu)))^.5;


if del_nu=0 %doesnt travel at all
    A=0; 
    error("Error. True anomaly did not change")
end 


if dm == -1 %long way calculation
    del_nu=2*pi-del_nu; 

end
  %check del_nu and correct for direction of motion conditional
  
psi=0; c2=.5; c3=1/6; 
psi_up=4*pi*pi; 
psi_low= -4*pi*pi; 

increment= .1; %increment value to change psi_low or psi_up 

while abs(tof-dt)>1e-6 
    sqrt_c2=c2^.5;
    y=mag_r0+mag_rf+A*(psi*c3-1)/sqrt_c2;
    
    if A>0 && y<0
        psi_low=increment+psi_low;
    end %conditional to increase lower bound 

    x=(y/c2)^.5;
    dt=x^3*c3+A*y^.5/(3.986e5)^.5;

    if dt<tof 
        psi=psi_low;
    else 
        psi_up=psi;
        %if calculated change in time is smaller than given tof set
        %psi to lower bound value if its bigger than given tof set psi to
        %upper bound value
    end 
        % psi bound condtional based on difference between calculated dt
        % and given tof 

     psi=(psi_up+psi_low)*.5; 
        %average the upper and lower limit and pick mid point value as new
        %psi



    tol= 1e-6; %zero tolerance critera (what we consider to be essentially zero)

    if psi>tol %conditional to check if psi isnt close to zero

        psi_root=psi^.5 ; psi_rootcube=psi^1.5; 
    
        c2=(1-cos(psi_root))/psi;
        c3=(psi_root-sin(psi_root))/psi_rootcube;

    elseif psi<tol  %less than zero (hyperbolic trig function)

        psi_root=(-psi)^.5 ; psi_rootcube=(-psi)^1.5;
        
        c2=(1-cosh(psi_root))/psi;
        c3=(sinh(psi_root)-psi_root)/psi_rootcube

    else %psi is essentially zero (w/in [-tol, +tol])
        c2=1/2; c3=1/6; 
   
    end 
        %psi check conditional 

end %(While loop)

end 
    %end of function def



