clear
close all

%%% phase 0.1 for no ML
%%% phase 0.2 for stable evolution %%%
%%% phase 0.3 for stable evolution %%%
%%% phase 0.4 for pulse splitting %%%
%%% phase -0.2 for reverse SA

rho = 0.6;                % ratio of the OC
alpha_1 = 0.5;            % output ratio

phase = -0.5;              % -0.5
lambda_c = 1064;          % central wavelength, nm
BWnm_g = 150;             % gain bandwidth, nm
BWnm_f = 0.5;             % CFBG bandwidth, nm
beta_fbg = -27;           % CFBG dispersion,ps^2

%%%%%%%%调节光纤参数%%%%%%%%
beta = 0.018;             % dispersion of SMF
beta1 = 0.02;             % dispersion of YDF
gama = 1/1000;            % nonlinearity of fiber，1/1000

BW = (BWnm_g*0.3/((lambda_c/1000)^2))*pi;    % gain bandwidth, THz
BW_f = (BWnm_f*0.3/((lambda_c/1000)^2))*pi;  % CFBG bandwidth, THz

g0=3;                   % small-signal gain 
Es=1500;                 % saturation energy,800

%%%%%%%%%调节光路参数%%%%%%%%%
distan1 = 0.7;              % length of YDF
distan2 = 3.0;              % length of SMF
distan3 = 1.5;              % length of linear arm

%%%%%%%%循环圈数/输出耦合%%%%%%%%%%%%%
N_nr=500;               % Roundtrip, 500

%划分时域频域网格
nt=2048*16; Tmax=1000;     %时间窗口, 2048*2
nt1=256;              %白噪声带宽256(调整带宽)
%定义各步长
step_num1=round(distan1*50);
step_num2=round(distan2*50);
step_num3=round(distan3*50);

step1=distan1/step_num1;
step2=distan2/step_num2;
step3=distan3/step_num3;

%时域频域
dtau=(-nt/2:nt/2-1).*2*Tmax/nt;
omega=[(0:nt/2-1),(-nt/2:-1)].*pi/Tmax;

%%%%%%%%%%输入信号%%%%%%%%%%%%%%%
amp_temp=0.1.*abs(wgn(1,nt1,1));  %设定有效白噪声, 0.1
amp(1,1:nt/2-nt1/2)=0;  %输入信号
amp(1,nt/2-nt1/2+1:nt/2+nt1/2)=amp_temp;
amp(1,nt/2+nt1/2+1:nt)=0;
% amp=sech(dtau./5);  %取10的时候底座能量应该已经足够大了
uu=amp; 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
dispersion1_u=exp(1i*0.5*beta1*omega.^2*step1/2);  % YDF
dispersion2_u=exp(1i*0.5*beta*omega.^2*step2/2);   % SMF
dispersion3_u=exp(1i*0.5*beta*omega.^2*step3/2);   % SMF in linear arm

%记录矩阵
E_p=zeros(1,N_nr);
E_p1=zeros(1,N_nr);
E_p2=zeros(1,N_nr);
%耦合器臂输出
output_nl1=zeros(N_nr,nt);
output_os1=zeros(N_nr,nt);
output_oslog1=zeros(N_nr,nt);
%单臂输出
output_nl2=zeros(N_nr,nt);
output_os2=zeros(N_nr,nt);
output_oslog2=zeros(N_nr,nt);

%--------------------
tic
for nr=1:N_nr
    disp(nr)
    
    uu1=uu.*sqrt(rho);
    uu2=1i*uu.*sqrt(1-rho);
    % uu2=1i*uu.*sqrt(1-rho).*exp(-1i*phase*pi);
    
    %%%%% clockwise propagation %%%%
    % 0.7 m YDF
    for n=1:step_num1 
        E_p1(1,nr)=trapz(dtau,abs(uu1).^2);  
        g_f=g0.*exp(-E_p1(1,nr)/Es);
        uu_temp1=ifft(uu1).*dispersion1_u.*exp(-omega.^2*g_f/(BW^2)*step1/2+g_f*step1/2);
        uu_temp2=fft(uu_temp1);
        uu1=uu_temp2.*exp(1i*gama*(abs(uu_temp2).^2)*step1);
        uu_temp1=ifft(uu1).*dispersion1_u.*exp(-omega.^2*g_f/(BW^2)*step1/2+g_f*step1/2);
        uu1=fft(uu_temp1);
    end
    
    % 3.0 m SMF
    for n=1+step_num1:step_num1+step_num2     
        uu_temp1=ifft(uu1).*dispersion2_u;
        uu1=fft(uu_temp1);
        uu_temp1=uu1.*exp(step2*1i*gama*(abs(uu1).^2));
        uu_temp1=ifft(uu_temp1).*dispersion2_u;
        uu1=fft(uu_temp1);
    end
    uu1=uu1.*exp(1i*phase*pi);
    
    %%%%% anti-clockwise propagation %%%%
    % 3.0 m SMF
    for n=1:step_num2     
        uu_temp2=ifft(uu2).*dispersion2_u;
        uu2=fft(uu_temp2);
        uu_temp2=uu2.*exp(step2*1i*gama*(abs(uu2).^2));
        uu_temp2=ifft(uu_temp2).*dispersion2_u;
        uu2=fft(uu_temp2);
    end
     
    % 0.7 m YDF
    for n=1+step_num2:step_num1+step_num2
        E_p2(1,nr)=trapz(dtau,abs(uu2).^2); 
        g_f=g0.*exp(-E_p2(1,nr)/Es);
        uu_temp2=ifft(uu2).*dispersion1_u.*exp(-omega.^2*g_f/(BW^2)*step1/2+g_f*step1/2);
        uu2=fft(uu_temp2);
        uu2=uu2.*exp(1i*gama*(abs(uu2).^2)*step1);
        uu_temp2=ifft(uu2).*dispersion1_u.*exp(-omega.^2*g_f/(BW^2)*step1/2+g_f*step1/2);
        uu2=fft(uu_temp2);
    end
    
    % OC
    % output_u1=uu1./sqrt(2)+1i*uu2./sqrt(2);
    output_u1 = uu1.*sqrt(rho)+1i.*uu2.*sqrt(1-rho);  % "-" for origin
    
    E_p(1,nr)=trapz(dtau,abs(output_u1).^2);
    uu = 1i.*uu1.*sqrt(1-rho)+uu2.*sqrt(rho);        % -1i.*uu1.*sqrt(1-rho)+uu2.*sqrt(rho)
    output_nl1(nr,:)=abs(uu).^2;
    
    output_os1(nr,:)=abs(fftshift(ifft(output_u1))).^2;
    output_oslog1(nr,:)=10.*log10(mat2gray(output_os1(nr,:)));
    
    % linear arm, 1.5 m SMF
    for n=1:step_num3      
        uu_temp=ifft(uu).*dispersion3_u;
        uu=fft(uu_temp);
        uu_temp=uu.*exp(step3*1i*gama*(abs(uu).^2));
        uu_temp=ifft(uu_temp).*dispersion3_u;
        uu=fft(uu_temp);
    end
    
    % BPF
    f_BW = exp(-(omega./BW_f).^4);    % Super-Gaussian filter
    uu = fft(ifft(uu).*f_BW.*exp(1i*0.5*beta_fbg.*(omega.^2)));
    
    uu=uu.*sqrt(1-alpha_1);
    output_u2=uu.*sqrt(alpha_1);
    output_nl2(nr,:)=abs(uu).^2;
    output_os2(nr,:)=abs(fftshift(ifft(uu))).^2;
    output_oslog2(nr,:)=10.*log10(mat2gray(output_os2(nr,:)));
    
    for n=1:step_num3      
        uu_temp=ifft(uu).*dispersion3_u;
        uu=fft(uu_temp);
        uu_temp=uu.*exp(step3*1i*gama*(abs(uu).^2));
        uu_temp=ifft(uu_temp).*dispersion3_u;
        uu=fft(uu_temp);
    end
end
toc

%% Plot %%
temp1=fftshift(ifft(output_u1));  
temp1_1=abs(temp1).^2;    
temp1_re=10.*log10(mat2gray(temp1_1));
temp2=fftshift(ifft(output_u2));  
temp2_1=abs(temp2).^2;    
temp2_re=10.*log10(mat2gray(temp2_1));
xx_axis=fftshift(omega)+lambda_c;

%%
figure(1); clf;
subplot(211);
plot(dtau,mat2gray(abs(output_u1).^2),'LineWidth',2); hold on;
plot(dtau,mat2gray(abs(output_u2).^2),'LineWidth',2);
axis([-Tmax Tmax 0 inf]);
set(gca,'LineWidth',1.5,'Fontsize',15);
xlabel('Time (ps)'); ylabel('Int.');
legend('OC Port','Single arm');
subplot(212);
plot(xx_axis,temp1_re,'LineWidth',2); hold on;
plot(xx_axis,temp2_re,'LineWidth',2); hold on;
axis([1060 1068 -40 10]);
set(gca,'LineWidth',1.5,'Fontsize',15);
xlabel('Wavelength (nm)'); ylabel('Int.(dB)')
legend('OC Port','Single arm');

lwff=[dtau',(mat2gray(abs(output_u2).^2))',xx_axis',temp2_re'];
%% 能量变化图
figure(2);
plot((1:N_nr),E_p,'.-','Markersize',8,'LineWidth',2);
set(gca,'LineWidth',2); set(gca,'Fontsize',20);
xlabel('Roundtrips'); ylabel('Energy(pJ)');
title(['Energy=' num2str(E_p(end)) 'pJ']);

%%
iitt=(dtau>=-Tmax & dtau<=Tmax);
figure(3); clf;
pcolor((1:N_nr),dtau(iitt)',(output_nl1(1:N_nr,iitt))'); shading interp; 
axis([1 N_nr -Tmax Tmax]); colorbar off; 
xlim([0 200]); ylim([-Tmax Tmax]);
set(gca,'LineWidth',1.5,'Fontsize',15); set(gca,'Layer','top');
ylabel('Time (ps)'); xlabel('Roundtrip'); 

%
omega_re=fftshift(omega);
iiww=(omega_re>=-5 & omega_re<=5);
figure(4); clf; 
pcolor((1:N_nr),omega_re(iiww)',(output_oslog1(1:end,iiww))'); shading interp; 
colorbar off; ylim([-2 2]); xlim([0 200]);  % axis([1 N_nr -Tmax Tmax]);
set(gca,'LineWidth',1.5,'Fontsize',15); set(gca,'Layer','top');
ylabel('Frequency (THz)'); xlabel('Roundtrip');  caxis([-20 0])
load 'mycolor'; colormap(mycolor);

%%
% osexp=xlsread('OSexp.xlsx'); 
% osexp_norm=10.*log10(mat2gray(10.^(osexp(:,6)./10)));
figure(5); clf;
% subplot(211);
% plot(xx_axis,output_oslog1(2,:),'LineWidth',2); hold on;
plot(xx_axis,temp1_re,'LineWidth',2); hold on;
xlim([1060 1070]); ylim([-30 5]);
set(gca,'ytick',(-30:30:0));
set(gca,'LineWidth',2,'Fontsize',16);
% subplot(212);
% plot(osexp(:,5),osexp_norm,'LineWidth',2,'color',[0.6 0 0]); hold on;
% xlim([1090 1110]); ylim([-30 5]);
% set(gca,'ytick',(-30:30:0));
% set(gca,'LineWidth',2,'Fontsize',16);
xlabel('Wavelength (nm)');

%%
I_norm2=mat2gray(abs(output_u2).^2);  iit2=(I_norm2>=0.5);
wid2=max(dtau(iit2))-min(dtau(iit2));
figure(6); clf;
plot(dtau,mat2gray(abs(output_u1).^2),'LineWidth',2); hold on;
plot(dtau,mat2gray(abs(output_u2).^2),'LineWidth',2);
axis([-Tmax Tmax 0 inf]); ylim([0 1]); set(gca,'ytick',(0:0.5:1));
set(gca,'LineWidth',2,'Fontsize',16);
xlabel('Time (ps)'); title(['Width=' num2str(wid2) 'ps'])
legend('OC Port','Output');
 