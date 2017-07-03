function y = fitDE_extract_x(pop)
  pop_dxr = pop(:,4:end);
  y = pop_dxr(:,end/3+1:2*end/3);
end
