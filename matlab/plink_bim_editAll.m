clear;
% Assign temporary chromosome/position keys to PLINK BIM records.
% IMPORTANT: C... keys are internal workflow identifiers, not Ensembl/dbSNP rsIDs.
% Final public identifiers must be added with python/annotate_panel_rsids.py.
%chromosome   SNP编号       SNP在基因组上的位置    碱基对坐标       次等位基因    主等位基因
%1                  	.                   0                                   142381          A                   G
%2025.9.28，原来的程序是每个染色体处理，从MGI下载的.vcf文件包含了所有染色体，重命名的方法需要改变。
t=clock;
fprintf('start time %d:%d:%2.1f\n',t(4),t(5),t(6));

code_dir=fileparts(mfilename('fullpath'));
supp_root=fileparts(code_dir);
input_dir=fullfile(supp_root,'input');
output_dir=fullfile(supp_root,'output');
if ~exist(output_dir,'dir'), mkdir(output_dir); end
fno=fullfile(input_dir,'mouse_GenPro_v6.bim');
fnr=fullfile(output_dir,'mouse_GenPro_v6.bim');

fp=fopen(fno,'r');
% fp=fopen(fnr,'r');
fdata=fread(fp,'char');
fclose(fp);
fnw=fnr;
fpw=fopen(fnw,'w');

Line=find(fdata==10);
Lidx=1;
L=length(Line);
pcL=L/10;

line=fdata(1:Line(Lidx));
for n=1:L-1,
    tab=find(line==9);%find tab charictor
    %read snp cordirate
    ta=sprintf('%s',line(1:tab(1)));
    k=sscanf(ta,'%d');
    locate=line(tab(3)+1:tab(4));
    pre=sprintf('C%dR',k);
    new_line=[line(1:tab(1))',pre,locate',line(tab(2)+1:end-1)'];
    fprintf(fpw,'%s',new_line);
    line=fdata(Line(n):Line(n+1));
    Lidx=Lidx+1;
    if(Lidx>pcL)
        t=clock;
        fprintf('%2.1f at time %d:%d:%2.1f\n',n*100/L,t(4),t(5),t(6));
        Lidx=1;
    end;
end;
%name of all Bulls line
tab=find(line==9);%find tab charictor
%read snp cordirate
locate=line(tab(3)+1:tab(4));
ta=sprintf('%s',line(1:tab(1)));
k=sscanf(ta,'%d');
pre=sprintf('C%dR',k);
new_line=[line(1:tab(1))',pre,locate',line(tab(2)+1:end)'];
fprintf(fpw,'%s',new_line);

fclose(fpw);

