clc;clear;

indexpp=0;
for dnum=1:3
    for kappaAindex = 1:4
        for rhonum = 1:3
            indexpp = indexpp+1;
            fprintf('Case%.d\n',indexpp);
            kappaAbox = [1/2, 1/10,1/100,1/10000];
            kappaA = kappaAbox(kappaAindex);
            test_qp;
        end
    end
end