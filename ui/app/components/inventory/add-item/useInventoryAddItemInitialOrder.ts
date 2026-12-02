import { nextTick, watch, type ComputedRef, type Ref } from 'vue'
import type { useInventoryOrdersQuery } from '~/composables/inventory/useInventoryOrderQuery'
import type { AddItemFormState } from '~/components/inventory/add-item/inventoryAddItemForm.utils'

type UseInventoryAddItemInitialOrderParams = {
  open: ComputedRef<boolean>
  // Order the window was opened for, e.g. `59`. `null` = opened without an order (dashboard).
  initialOrderId: ComputedRef<number | null>
  formState: Ref<AddItemFormState>
  selectedOrderId: Ref<string>
  ordersQuery: ReturnType<typeof useInventoryOrdersQuery>
  applyOrderPrefill: () => Promise<void>
}

/**
 * When the add-item window is opened for one order ("Check in item" on the orders page),
 * does the three manual steps for the user: picks the item type of the ordered material,
 * picks the order, and runs the same prefill as the "Prefill" button.
 *
 * Call this after the form's other `watch(open, ...)` are set up: they empty the form
 * on opening, and this one has to run after them.
 */
export const useInventoryAddItemInitialOrder = ({
  open,
  initialOrderId,
  formState,
  selectedOrderId,
  ordersQuery,
  applyOrderPrefill,
}: UseInventoryAddItemInitialOrderParams): void => {
  const toast = useToast()

  watch(open, async (isOpen) => {
    const orderId = initialOrderId.value
    if (!isOpen || orderId === null) {
      return
    }

    const orders = ordersQuery.data.value ?? []
    const order = orders.find((candidateOrder) => candidateOrder.id === orderId)
    if (!order) {
      toast.add({
        title: `Could not prefill from order #${orderId}`,
        description: `Order #${orderId} was not found. Fill in the form manually.`,
        color: 'warning',
        duration: 4000,
      })
      return
    }

    // The order list in the window is narrowed by item type, so without one the order cannot be picked.
    const itemTypeId = order.material.item_type?.id
    if (!itemTypeId) {
      toast.add({
        title: `Could not prefill from order #${orderId}`,
        description: 'The ordered material has no item type. Fill in the form manually.',
        color: 'warning',
        duration: 4000,
      })
      return
    }

    // Each step waits for the form's own watchers: changing the item type clears
    // the selected order, and changing the order clears the link to the source order.
    formState.value.itemTypeId = String(itemTypeId)
    await nextTick()
    selectedOrderId.value = String(orderId)
    await nextTick()
    await applyOrderPrefill()
  })
}
