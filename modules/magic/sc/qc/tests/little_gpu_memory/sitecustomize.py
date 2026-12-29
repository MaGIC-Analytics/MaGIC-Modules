"""On the Python path of a task, this leaves RAPIDS and CuPy 100 kB of the GPU's memory."""
import rmm

rmm.mr.set_current_device_resource(rmm.mr.LimitingResourceAdaptor(rmm.mr.CudaMemoryResource(), 100000))
