function y = fitDE_extract_d(pop)
  pop_dxr = pop(:,4:end);
  y = pop_dxr(:,1:end/3);
end
