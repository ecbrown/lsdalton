add_lsdalton_runtest(NAME energy LABELS "runtest;pcm;ContinuousIntegration")

# Conditionally available tests
if(ENABLE_RSP)
  add_lsdalton_runtest(NAME linear_response LABELS "runtest;pcm;lsresponse;ContinuousIntegration")
  add_lsdalton_runtest(NAME quadratic_response LABELS "runtest;pcm;lsresponse")
  add_lsdalton_runtest(NAME cubic_response LABELS "runtest;pcm;lsresponse;ContinuousIntegration")
endif()
