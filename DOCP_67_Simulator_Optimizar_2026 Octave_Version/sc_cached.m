function index = sc_cached(L,reply2)
% run_shortcircuit with memory: the currents do not depend on the dial settings, so each fault is solved once
persistent C
global loadsflag Rf
if isempty(C), C=containers.Map(); end
key=[reply2 sprintf('%.15g,',L,loadsflag,Rf)];
if ~isKey(C,key), C(key)=run_shortcircuit(L,reply2); end
index=C(key);
end
